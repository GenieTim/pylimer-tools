#include <pybind11/pybind11.h>

namespace py = pybind11;

void
init_pylimer_bound_box(py::module_&);
void
init_pylimer_bound_atom(py::module_&);
void
init_pylimer_bound_molecule(py::module_&);
void
init_pylimer_bound_universe(py::module_&);
void
init_pylimer_bound_universe_sequence(py::module_&);

void
init_pylimer_bound_entities(py::module_& m)
{
  init_pylimer_bound_box(m);
  init_pylimer_bound_atom(m);
  init_pylimer_bound_molecule(m);
  init_pylimer_bound_universe(m);
  init_pylimer_bound_universe_sequence(m);
}
