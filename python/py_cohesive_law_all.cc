/**
 * @file   py_cohesive_law_all.cc
 * @author Roxane Ferry <roxane.ferry@epfl.ch>
 *
 * @section LICENSE
 *
 * cRacklet - A spectral boundary integral method for interface fracture simulation
 * Copyright (©) 2012 - 2013 Fabian Barras
 *               2014 EPFL (Ecole Polytechnique Fédérale de Lausanne)
 *               Laboratory (LSMS - Laboratoire de Simulation en Mécanique des Solides)
 * 
 * cRacklet is free software: you can redistribute it and/or modify it under the terms 
 * of the GNU General Public License as published by the Free Software Foundation, 
 * either version 3 of the License, or (at your option) any later version.
 * 
 * cRacklet is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; 
 * without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  
 * See the GNU General Public License for more details.
 * 
 * You should have received a copy of the GNU General Public License along with this program.  
 * If not, see <http://www.gnu.org/licenses/>.
 */
/* -------------------------------------------------------------------------- */
#include <cohesive_law_all.hh>
/* -------------------------------------------------------------------------- */
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
/* -------------------------------------------------------------------------- */
using namespace pybind11::literals;

namespace py = pybind11;
/* -------------------------------------------------------------------------- */
namespace cracklet {
/* -------------------------------------------------------------------------- */
    
void register_cohesive_law_all(py::module& mod) {
  py::class_<CohesiveLawAll,CohesiveLaw>(mod, "CohesiveLawAll")
    .def(py::init<>())
    .def("initRegularFormulation",&CohesiveLawAll::initRegularFormulation)
    .def("initRestrengtheningFormulation",&CohesiveLawAll::initRestrengtheningFormulation,
      py::arg("crit_op_2"), py::arg("crit_op_3"),
      "Initialize the restrengthening formulation with two critical openings.")
    .def("initDualFormulation",&CohesiveLawAll::initDualFormulation,
      py::arg("int_nor_op"), py::arg("int_shr_op"),
      py::arg("int_nor_str"), py::arg("int_shr_str"),
      "Initialize the dual formulation with two critical openings and two critical strengths.")
    .def("initMultiFormulation",&CohesiveLawAll::initMultiFormulation,
      py::arg("op_list"), py::arg("str_list"),
      "Initialize the multi formulation with a list of critical openings and strengths.")
    .def("initExponentialFormulation",&CohesiveLawAll::initExponentialFormulation)
    .def("initInterfaceConditions",&CohesiveLawAll::initInterfaceConditions,
      "Initialize interface fields")
    .def("updateInterfaceConditions",&CohesiveLawAll::updateInterfaceConditions,
      "Compute interface tractions and velocities in function of the new strength profile")
    .def("restart",&CohesiveLawAll::restart,py::arg("pausing"),py::arg("nele_2d"),
      "Method used in restart framework but no history-dependant variable within this law");
}

} // namespace cracklet
