#ifdef OPENMP_FOUND
#include <catch2/reporters/catch_reporter_event_listener.hpp>
#include <catch2/reporters/catch_reporter_registrars.hpp>
#include <omp.h>

namespace {
/**
 * @brief Restores the process's initial OpenMP thread settings after every
 * test case.
 *
 * All test cases run in one process, so a test that calls
 * `omp_set_num_threads` or `omp_set_dynamic` would otherwise limit every test
 * that runs after it.
 */
class OmpSettingsListener : public Catch::EventListenerBase
{
public:
  using Catch::EventListenerBase::EventListenerBase;

  void testRunStarting(const Catch::TestRunInfo&) override
  {
    this->initialMaxThreads = omp_get_max_threads();
    this->initialDynamic = omp_get_dynamic();
  }

  void testCaseEnded(const Catch::TestCaseStats&) override
  {
    omp_set_dynamic(this->initialDynamic);
    omp_set_num_threads(this->initialMaxThreads);
  }

private:
  int initialMaxThreads = 1;
  int initialDynamic = 0;
};
} // namespace

CATCH_REGISTER_LISTENER(OmpSettingsListener)
#endif
