//===-- Test driver for Omega floating-point exception control ---*- C++ -*-===/
//
/// \file
/// \brief Test driver for Omega floating-point exception control
///
/// This driver tests the capabilities of Omega to unmask floating-point
/// exceptions. It intentionally causes an exception and is expected to fail.
//
//===-----------------------------------------------------------------------===/

#include "FloatExcept.h"
#include "MachEnv.h"
#include <csetjmp>
#include <csignal>

using namespace OMEGA;

static sigjmp_buf JumpBuffer;

extern "C" void signalHandler(int /*sig*/) {
   // Jump back to normal execution context and restore the signal mask
   siglongjmp(JumpBuffer, 1);
}

void divByZero() {
   volatile double D0   = 0.0;
   volatile double D1   = 1.0;
   volatile double DInf = D1 / D0;
}

int main(int argc, char **argv) {
   MPI_Init(&argc, &argv);
   MachEnv::init(MPI_COMM_WORLD);

   MachEnv *DefEnv = OMEGA::MachEnv::getDefault();
   OMEGA_REQUIRE(DefEnv->getNumTasks() == 1,
                 "Floating-point Exceptions Test requires one task FAIL");

   initLogging(DefEnv);

   struct sigaction SigAction{};
   SigAction.sa_handler = signalHandler;
   sigemptyset(&SigAction.sa_mask);

   sigaction(SIGFPE, &SigAction, nullptr);
   // Some systems, macOS on Apple M-series for example, raise SIGILL on fp
   // divide by zero
   sigaction(SIGILL, &SigAction, nullptr);

   FloatExceptStatus Status = enableFloatExceptions();
   CHECK_ERROR_ABORT(
       Status.Err,
       "Floating-point Exceptions Tests enableFloatExceptions() FAIL");

   if (sigsetjmp(JumpBuffer, 1) == 0) {
      divByZero();
   } else { // We should return here after catching the exception
      MPI_Finalize();
      return EXIT_SUCCESS;
   }

   // If we get here that means the exception was not caught, and the test
   // failed
   LOG_INFO("Floating-point Exceptions Tests exception not caught FAIL");
   MPI_Finalize();
   return EXIT_FAILURE;
}
