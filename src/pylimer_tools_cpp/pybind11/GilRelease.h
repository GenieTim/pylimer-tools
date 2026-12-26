#pragma once

#include <pybind11/pybind11.h>

namespace pylimer_tools::bindings {

/**
 * @brief Run a bound method without the GIL, so that other Python threads can
 * proceed. Only for methods which neither touch Python objects nor call back
 * into Python (except through trampolines, which re-acquire the GIL).
 */
using ReleaseGil = pybind11::call_guard<pybind11::gil_scoped_release>;

} // namespace pylimer_tools::bindings
