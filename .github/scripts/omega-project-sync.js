'use strict';

// Synchronizes PR review state, pending reviewers, and safe lifecycle statuses
// between E3SM-Project/Omega and Omega's GitHub Project V2.
//
// Safety invariants:
// - Never mutates repository issues or PRs (token only has organization_projects:write
//   and read-only repo permissions).
// - Never promotes an open item out of "Needs Triage" or "Parked" (human integrators
//   exclusively own triage and priority decisions).

const BLOCKING_LABELS = new Set(['do not merge', 'polaris pr required']);

const PRIORITY_RANK = {
  'P0 - Blocker': 0,
  'P1 - High': 1,
  'P2 - Medium': 2,
  'P3 - Low': 3,
};

const ACCEPTED_ISSUE_STATUSES = new Set([
  'Backlog',
  'In Progress',
  'In Review',
  'Ready to Integrate',
  'Done',
]);

const PROJECT_SCHEMA_QUERY = `
  query($owner: String!, $number: Int!) {
    organization(login: $owner) {
      projectV2(number: $number) {
        id
        fields(first: 50) {
          nodes {
            ... on ProjectV2SingleSelectField {
              id
              name
              options { id name }
            }
            ... on ProjectV2Field {
              id
              name
            }
          }
        }
      }
    }
  }
`;

const ITEM_FIELDS_FRAGMENT = `
  id
  project { id }
  fieldValues(first: 20) {
    nodes {
      ... on ProjectV2ItemFieldSingleSelectValue {
        name
        field { ... on ProjectV2SingleSelectField { name } }
      }
      ... on ProjectV2ItemFieldTextValue {
        text
        field { ... on ProjectV2Field { name } }
      }
    }
  }
`;

const TEXT_FIELDS = new Set(['Waiting On Approval', 'Opened By']);

const PR_NODE_FRAGMENT = `
  id
  number
  state
  isDraft
  headRefOid
  reviewDecision
  author { login }
  labels(first: 30) { nodes { name } }
  reviewRequests(first: 30) {
    nodes {
      requestedReviewer {
        ... on User { login }
        ... on Team { slug }
      }
    }
  }
  latestReviews(first: 30) {
    nodes {
      author { login }
      state
    }
  }
  timelineItems(first: 100, itemTypes: [REVIEW_REQUESTED_EVENT, REVIEW_REQUEST_REMOVED_EVENT]) {
    nodes {
      __typename
      ... on ReviewRequestedEvent {
        requestedReviewer {
          ... on User { login }
          ... on Team { slug }
        }
      }
      ... on ReviewRequestRemovedEvent {
        requestedReviewer {
          ... on User { login }
          ... on Team { slug }
        }
      }
    }
  }
  closingIssuesReferences(first: 10) {
    nodes {
      projectItems(first: 20) { nodes { ${ITEM_FIELDS_FRAGMENT} } }
    }
  }
  projectItems(first: 20) { nodes { ${ITEM_FIELDS_FRAGMENT} } }
`;

const ISSUE_NODE_FRAGMENT = `
  id
  number
  state
  stateReason
  author { login }
  projectItems(first: 20) { nodes { ${ITEM_FIELDS_FRAGMENT} } }
`;

const SINGLE_PR_QUERY = `
  query($owner: String!, $repo: String!, $number: Int!) {
    repository(owner: $owner, name: $repo) {
      pullRequest(number: $number) { ${PR_NODE_FRAGMENT} }
    }
  }
`;

const OPEN_PRS_QUERY = `
  query($owner: String!, $repo: String!, $cursor: String) {
    repository(owner: $owner, name: $repo) {
      pullRequests(states: OPEN, first: 100, after: $cursor) {
        pageInfo { hasNextPage endCursor }
        nodes { ${PR_NODE_FRAGMENT} }
      }
    }
  }
`;

const SINGLE_ISSUE_QUERY = `
  query($owner: String!, $repo: String!, $number: Int!) {
    repository(owner: $owner, name: $repo) {
      issue(number: $number) { ${ISSUE_NODE_FRAGMENT} }
    }
  }
`;

const OPEN_ISSUES_QUERY = `
  query($owner: String!, $repo: String!, $cursor: String) {
    repository(owner: $owner, name: $repo) {
      issues(states: OPEN, first: 100, after: $cursor) {
        pageInfo { hasNextPage endCursor }
        nodes { ${ISSUE_NODE_FRAGMENT} }
      }
    }
  }
`;

const ADD_ITEM_MUTATION = `
  mutation($projectId: ID!, $contentId: ID!) {
    addProjectV2ItemById(input: { projectId: $projectId, contentId: $contentId }) {
      item { id }
    }
  }
`;

const UPDATE_SINGLE_SELECT_MUTATION = `
  mutation($projectId: ID!, $itemId: ID!, $fieldId: ID!, $optionId: String!) {
    updateProjectV2ItemFieldValue(input: {
      projectId: $projectId,
      itemId: $itemId,
      fieldId: $fieldId,
      value: { singleSelectOptionId: $optionId }
    }) { projectV2Item { id } }
  }
`;

const UPDATE_TEXT_MUTATION = `
  mutation($projectId: ID!, $itemId: ID!, $fieldId: ID!, $text: String!) {
    updateProjectV2ItemFieldValue(input: {
      projectId: $projectId,
      itemId: $itemId,
      fieldId: $fieldId,
      value: { text: $text }
    }) { projectV2Item { id } }
  }
`;

const CLEAR_FIELD_MUTATION = `
  mutation($projectId: ID!, $itemId: ID!, $fieldId: ID!) {
    clearProjectV2ItemFieldValue(input: {
      projectId: $projectId,
      itemId: $itemId,
      fieldId: $fieldId
    }) { projectV2Item { id } }
  }
`;

function parsePositiveInt(raw, label) {
  const num = Number(raw);
  if (!Number.isInteger(num) || num <= 0) {
    throw new Error(`Invalid ${label}: expected positive integer, got ${JSON.stringify(raw)}`);
  }
  return num;
}

function readItemFields(projectItem) {
  const values = {};
  for (const node of projectItem?.fieldValues?.nodes || []) {
    const fieldName = node?.field?.name;
    if (!fieldName) continue;
    if (typeof node.name === 'string') values[fieldName] = node.name;
    else if (typeof node.text === 'string') values[fieldName] = node.text;
  }
  return values;
}

function findProjectItem(projectItems, projectId) {
  const item = (projectItems?.nodes || []).find((n) => n?.project?.id === projectId);
  return item ? { id: item.id, fields: readItemFields(item) } : null;
}

async function loadProjectSchema(github, owner, number) {
  const data = await github.graphql(PROJECT_SCHEMA_QUERY, { owner, number });
  const project = data?.organization?.projectV2;
  if (!project) {
    throw new Error(`Project #${number} not found in organization ${owner}`);
  }

  const fields = {};
  for (const node of project.fields.nodes || []) {
    if (!node?.name) continue;
    const options = {};
    for (const opt of node.options || []) options[opt.name] = opt.id;
    fields[node.name] = { id: node.id, options };
  }

  for (const required of ['Status', 'Priority', 'Review State', 'Waiting On Approval', 'Opened By']) {
    if (!fields[required]) {
      throw new Error(`Required field "${required}" missing from Project #${number}`);
    }
  }
  return { id: project.id, fields };
}

function formatHandles(handleSet) {
  return Array.from(handleSet)
    .filter(Boolean)
    .sort()
    .map((h) => `@${h}`)
    .join(' ');
}

function formatAuthor(node) {
  return node?.author?.login ? `@${node.author.login}` : '';
}

function derivePrReview(pr) {
  const author = pr.author?.login || '';
  const everRequested = new Set();
  for (const ev of pr.timelineItems?.nodes || []) {
    const reviewer = ev?.requestedReviewer;
    const handle = reviewer?.login || reviewer?.slug;
    if (!handle) continue;
    if (ev.__typename === 'ReviewRequestedEvent') everRequested.add(handle);
    else if (ev.__typename === 'ReviewRequestRemovedEvent') everRequested.delete(handle);
  }

  const currentRequested = new Set();
  for (const req of pr.reviewRequests?.nodes || []) {
    const reviewer = req?.requestedReviewer;
    const handle = reviewer?.login || reviewer?.slug;
    if (handle) currentRequested.add(handle);
  }

  const approved = new Set();
  const changesRequested = new Set();
  const commented = new Set();
  for (const rev of pr.latestReviews?.nodes || []) {
    const handle = rev?.author?.login;
    if (!handle || handle === author) continue;
    if (rev.state === 'APPROVED') approved.add(handle);
    else if (rev.state === 'CHANGES_REQUESTED') changesRequested.add(handle);
    else if (rev.state === 'COMMENTED') commented.add(handle);
  }

  // Keep requested reviewers in "Waiting On Approval" until they approve or are removed,
  // even after they submit a comment-only review (which clears GitHub reviewRequests).
  const awaitingSet = new Set();
  if (pr.state === 'OPEN') {
    for (const h of currentRequested) {
      if (h !== author) awaitingSet.add(h);
    }
    for (const h of everRequested) {
      if (h !== author && !approved.has(h)) awaitingSet.add(h);
    }
  }

  let reviewState;
  if (pr.isDraft) {
    reviewState = 'Draft';
  } else if (changesRequested.size > 0 || pr.reviewDecision === 'CHANGES_REQUESTED') {
    reviewState = 'Changes Requested';
  } else if (approved.size > 0 || pr.reviewDecision === 'APPROVED') {
    reviewState = awaitingSet.size > 0 ? 'Partially Approved' : 'Approved';
  } else if (commented.size > 0) {
    reviewState = 'Under Review';
  } else {
    reviewState = 'Needs Review';
  }

  return {
    reviewState,
    waitingOnApproval: formatHandles(awaitingSet),
  };
}

function deriveActivePrStatus(pr, reviewState) {
  if (pr.isDraft) return 'In Progress';
  const labels = (pr.labels?.nodes || []).map((l) => (l?.name || '').toLowerCase());
  const blocked = labels.some((name) => BLOCKING_LABELS.has(name));
  if (reviewState === 'Approved' && !blocked) return 'Ready to Integrate';
  return 'In Review';
}

function inspectLinkedIssues(pr, projectId) {
  let bestPriority = null;
  let hasTriagedIssue = false;

  for (const issue of pr.closingIssuesReferences?.nodes || []) {
    const item = findProjectItem(issue?.projectItems, projectId);
    if (!item) continue;
    const priority = item.fields.Priority;
    const status = item.fields.Status;
    if (priority && Object.prototype.hasOwnProperty.call(PRIORITY_RANK, priority)) {
      hasTriagedIssue = true;
      if (!bestPriority || PRIORITY_RANK[priority] < PRIORITY_RANK[bestPriority]) {
        bestPriority = priority;
      }
    }
    if (status && ACCEPTED_ISSUE_STATUSES.has(status)) {
      hasTriagedIssue = true;
    }
  }
  return { bestPriority, hasTriagedIssue };
}

async function applyFieldUpdates(github, project, itemId, currentFields, desiredFields) {
  const changes = [];

  for (const [fieldName, desiredValue] of Object.entries(desiredFields)) {
    if (desiredValue === undefined) continue;
    const currentValue = currentFields[fieldName] ?? '';
    if (currentValue === desiredValue) continue;

    const field = project.fields[fieldName];
    if (TEXT_FIELDS.has(fieldName)) {
      if (desiredValue === '') {
        await github.graphql(CLEAR_FIELD_MUTATION, {
          projectId: project.id,
          itemId,
          fieldId: field.id,
        });
      } else {
        await github.graphql(UPDATE_TEXT_MUTATION, {
          projectId: project.id,
          itemId,
          fieldId: field.id,
          text: desiredValue,
        });
      }
    } else {
      const optionId = field.options[desiredValue];
      if (!optionId) {
        throw new Error(`Option "${desiredValue}" not found on field "${fieldName}"`);
      }
      await github.graphql(UPDATE_SINGLE_SELECT_MUTATION, {
        projectId: project.id,
        itemId,
        fieldId: field.id,
        optionId,
      });
    }
    changes.push(`${fieldName}: "${currentValue}" -> "${desiredValue}"`);
  }

  return changes;
}

async function syncPullRequest(github, core, project, pr, action) {
  if (!pr) return;

  let item = findProjectItem(pr.projectItems, project.id);
  let isNew = false;

  if (!item) {
    if (pr.state !== 'OPEN') {
      core.info(`PR #${pr.number} is ${pr.state} and not on project; skipping.`);
      return;
    }
    const added = await github.graphql(ADD_ITEM_MUTATION, {
      projectId: project.id,
      contentId: pr.id,
    });
    item = { id: added.addProjectV2ItemById.item.id, fields: {} };
    isNew = true;
  }

  const { reviewState, waitingOnApproval } = derivePrReview(pr);
  const currentStatus = item.fields.Status || '';
  const currentPriority = item.fields.Priority || '';

  let desiredStatus;
  let desiredPriority;

  if (pr.state === 'MERGED') {
    desiredStatus = 'Done';
  } else if (pr.state === 'CLOSED') {
    desiredStatus = 'Parked';
  } else if (isNew) {
    const { bestPriority, hasTriagedIssue } = inspectLinkedIssues(pr, project.id);
    if (bestPriority) desiredPriority = bestPriority;
    desiredStatus = hasTriagedIssue
      ? deriveActivePrStatus(pr, reviewState)
      : 'Needs Triage';
  } else if (action === 'reopened' && (currentStatus === 'Parked' || currentStatus === 'Done')) {
    desiredStatus = currentPriority
      ? deriveActivePrStatus(pr, reviewState)
      : 'Needs Triage';
  } else if (currentStatus === 'Needs Triage' || currentStatus === 'Parked') {
    // Respect human triage and parking decisions on open PRs.
    desiredStatus = undefined;
  } else {
    desiredStatus = deriveActivePrStatus(pr, reviewState);
  }

  const changes = await applyFieldUpdates(github, project, item.id, item.fields, {
    Status: desiredStatus,
    Priority: desiredPriority,
    'Review State': reviewState,
    'Waiting On Approval': waitingOnApproval,
    'Opened By': formatAuthor(pr),
  });

  if (isNew || changes.length > 0) {
    core.info(`PR #${pr.number}${isNew ? ' (added)' : ''}: ${changes.join(', ') || 'no field changes'}`);
  } else {
    core.info(`PR #${pr.number}: already in sync`);
  }
}

async function syncIssue(github, core, project, issue, action) {
  if (!issue) return;

  let item = findProjectItem(issue.projectItems, project.id);
  let isNew = false;

  if (!item) {
    if (action !== 'opened' || issue.state !== 'OPEN') {
      core.info(`Issue #${issue.number} not on project for action "${action}"; skipping.`);
      return;
    }
    const added = await github.graphql(ADD_ITEM_MUTATION, {
      projectId: project.id,
      contentId: issue.id,
    });
    item = { id: added.addProjectV2ItemById.item.id, fields: {} };
    isNew = true;
  }

  const currentStatus = item.fields.Status || '';
  const currentPriority = item.fields.Priority || '';
  let desiredStatus;

  if (issue.state === 'CLOSED') {
    desiredStatus = issue.stateReason === 'NOT_PLANNED' ? 'Parked' : 'Done';
  } else if (isNew) {
    desiredStatus = 'Needs Triage';
  } else if (action === 'reopened' && (currentStatus === 'Done' || currentStatus === 'Parked')) {
    desiredStatus = currentPriority ? 'Backlog' : 'Needs Triage';
  }

  const changes = await applyFieldUpdates(github, project, item.id, item.fields, {
    Status: desiredStatus,
    'Opened By': formatAuthor(issue),
  });

  if (isNew || changes.length > 0) {
    core.info(`Issue #${issue.number}${isNew ? ' (added)' : ''}: ${changes.join(', ') || 'no field changes'}`);
  } else {
    core.info(`Issue #${issue.number}: already in sync`);
  }
}

async function fetchAllOpenPrs(github, owner, repo) {
  const prs = [];
  let cursor = null;
  while (true) {
    const data = await github.graphql(OPEN_PRS_QUERY, { owner, repo, cursor });
    const conn = data?.repository?.pullRequests;
    if (!conn) break;
    prs.push(...(conn.nodes || []));
    if (!conn.pageInfo?.hasNextPage) break;
    cursor = conn.pageInfo.endCursor;
  }
  return prs;
}

async function fetchAllOpenIssues(github, owner, repo) {
  const issues = [];
  let cursor = null;
  while (true) {
    const data = await github.graphql(OPEN_ISSUES_QUERY, { owner, repo, cursor });
    const conn = data?.repository?.issues;
    if (!conn) break;
    issues.push(...(conn.nodes || []));
    if (!conn.pageInfo?.hasNextPage) break;
    cursor = conn.pageInfo.endCursor;
  }
  return issues;
}

async function syncEvent({ github, context, core, projectOwner, projectNumber }) {
  const number = parsePositiveInt(projectNumber, 'projectNumber');
  const { owner, repo } = context.repo;
  const eventName = context.eventName;
  const action = context.payload?.action || '';

  const project = await loadProjectSchema(github, projectOwner, number);

  if (eventName === 'pull_request_target' || eventName === 'pull_request') {
    const prNumber = parsePositiveInt(context.payload?.pull_request?.number, 'pull_request.number');
    const data = await github.graphql(SINGLE_PR_QUERY, { owner, repo, number: prNumber });
    await syncPullRequest(github, core, project, data?.repository?.pullRequest, action);
    return;
  }

  if (eventName === 'workflow_run') {
    const headSha = context.payload?.workflow_run?.head_sha || '';
    const openPrs = await fetchAllOpenPrs(github, owner, repo);
    const matched = headSha ? openPrs.filter((pr) => pr.headRefOid === headSha) : [];
    const targets = matched.length > 0 ? matched : openPrs;
    core.info(
      matched.length > 0
        ? `Matched ${matched.length} PR(s) for review head SHA ${headSha.slice(0, 8)}`
        : `No open PR matched head SHA ${headSha.slice(0, 8)}; reconciling ${openPrs.length} open PRs`,
    );
    for (const pr of targets) {
      await syncPullRequest(github, core, project, pr, 'review_synced');
    }
    return;
  }

  if (eventName === 'issues') {
    const issueNumber = parsePositiveInt(context.payload?.issue?.number, 'issue.number');
    const data = await github.graphql(SINGLE_ISSUE_QUERY, { owner, repo, number: issueNumber });
    await syncIssue(github, core, project, data?.repository?.issue, action);
    return;
  }

  if (eventName === 'workflow_dispatch') {
    const rawPr = (context.payload?.inputs?.pr_number || '').trim();
    if (rawPr) {
      const prNumber = parsePositiveInt(rawPr, 'inputs.pr_number');
      const data = await github.graphql(SINGLE_PR_QUERY, { owner, repo, number: prNumber });
      await syncPullRequest(github, core, project, data?.repository?.pullRequest, 'manual_sync');
      return;
    }
    const openPrs = await fetchAllOpenPrs(github, owner, repo);
    core.info(`Reconciling ${openPrs.length} open PRs in ${owner}/${repo}`);
    for (const pr of openPrs) {
      await syncPullRequest(github, core, project, pr, 'manual_sync');
    }
    const openIssues = await fetchAllOpenIssues(github, owner, repo);
    core.info(`Reconciling ${openIssues.length} open issues in ${owner}/${repo}`);
    for (const issue of openIssues) {
      await syncIssue(github, core, project, issue, 'manual_sync');
    }
    return;
  }

  core.info(`Unhandled event "${eventName}"; nothing to do.`);
}

module.exports = { syncEvent };
