// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/** \file keep_alive_pybind11.hpp

  Call policy keeping the numpy arrays aliased by a Siconos object alive as long as the C++
  object itself, not only as long as its Python wrapper.

  Constructors and setters taking `alias_t` (and a few others, e.g. LagrangianLinearTIR)
  store a view on the data of their numpy arguments. py::keep_alive<1, N> ties argument N
  to the Python wrapper of the object. With py::smart_holder, the C++ object may outlive its
  wrapper: a relation created inside a function and linked to an interaction is owned by
  the interaction (shared_ptr) once the function returns, while its wrapper is freed. The
  arrays were then freed with the wrapper, and the relation read freed memory.

  keep_alive_with_object<Nurse, Patient> keeps argument Patient in a registry until the
  object (held by a smart_holder) of argument Nurse is destroyed: the registry holds a
  weak_ptr on the object, from its holder, and drops the arrays of the destroyed objects
  after each full garbage collection of Python (gc.callbacks, gc.collect() included) and
  each time the registry has doubled since the last clean-up: an array may live a little
  longer than its object. For other holders, or an object not owned by its holder (returned
  by reference), it behaves as py::keep_alive.

  It uses pybind11 internals (detail::instance, value_and_holder, memory::smart_holder):
  checked with pybind11 3.0 and 3.1.
*/

#ifndef KEEP_ALIVE_PYBIND11_HPP
#define KEEP_ALIVE_PYBIND11_HPP

#include <pybind11/pybind11.h>

#include <cstddef>
#include <memory>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace siconos::pybind11_utils {

/** Call policy: keep argument Patient alive as long as the C++ object of argument Nurse
 * (arguments numbered as for py::keep_alive: 1 = self, 0 = return value). */
template <std::size_t Nurse, std::size_t Patient>
struct keep_alive_with_object {};

namespace lifetime {

/** The objects kept alive for each C++ object, and the weak_ptr telling when it dies. */
class Registry {
  struct Entry {
    std::weak_ptr<void> owner;
    std::vector<pybind11::object> patients;
  };
  std::unordered_map<const void*, Entry> _entries;
  std::size_t _size_after_cleanup{0};

 public:
  /** Drop the objects kept for the destroyed C++ objects (released after the map is
   * updated: their deallocation may run any Python code). */
  void cleanup() {
    std::vector<pybind11::object> released;
    for (auto it = _entries.begin(); it != _entries.end();) {
      if (it->second.owner.expired()) {
        for (auto& patient : it->second.patients) released.push_back(std::move(patient));
        it = _entries.erase(it);
      } else {
        ++it;
      }
    }
    _size_after_cleanup = _entries.size();
  }

  void add(const std::shared_ptr<void>& owner, pybind11::handle patient) {
    if (_entries.size() >= 2 * _size_after_cleanup + 64) cleanup();
    Entry& entry = _entries[owner.get()];
    // a new object at the address of a destroyed one: drop what the old one kept
    const bool same_owner =
        !entry.owner.owner_before(owner) && !owner.owner_before(entry.owner);
    std::vector<pybind11::object> released;
    if (!same_owner || entry.owner.expired()) {
      released.swap(entry.patients);
      entry.owner = owner;
    }
    entry.patients.push_back(pybind11::reinterpret_borrow<pybind11::object>(patient));
  }
};

/** One registry per extension module; never destroyed (its Python objects must not be
 * released after the interpreter is finalized). Cleaned up after each full garbage
 * collection (generation 2). */
inline Registry& registry() {
  static auto* instance = [] {
    auto* created = new Registry();
    auto callback = pybind11::cpp_function(
        [created](const pybind11::str& phase, const pybind11::dict& info) {
          if (phase.cast<std::string>() == "stop" && info["generation"].cast<int>() == 2)
            created->cleanup();
        });
    pybind11::module_::import("gc").attr("callbacks").attr("append")(callback);
    return created;
  }();
  return *instance;
}

/** Keep patient alive as long as the C++ object of nurse (see the file documentation).
 *  \param constructing true when nurse is the object of the constructor being called: its
 *  holder is built after the call policies, by the dispatcher (type->init_instance(inst,
 *  nullptr) when not built yet); it is built here instead, by the same call. */
inline void keep_alive(pybind11::handle nurse, pybind11::handle patient, bool constructing) {
  namespace pyd = pybind11::detail;
  if (!nurse || !patient)
    pybind11::pybind11_fail("Could not activate keep_alive_with_object!");
  if (patient.is_none() || nurse.is_none()) return;

  const auto& tinfo = pyd::all_type_info(Py_TYPE(nurse.ptr()));
  if (!tinfo.empty() && tinfo[0]->holder_enum_v == pyd::holder_enum_t::smart_holder) {
    auto* inst = reinterpret_cast<pyd::instance*>(nurse.ptr());
    auto v_h = inst->get_value_and_holder(tinfo[0]);
    if (constructing && !v_h.holder_constructed()) v_h.type->init_instance(inst, nullptr);
    if (v_h.holder_constructed()) {
      auto& holder = v_h.holder<pybind11::memory::smart_holder>();
      if (holder.vptr && !holder.vptr_is_using_noop_deleter) {
        registry().add(holder.vptr, patient);
        return;
      }
    }
  }
  pyd::keep_alive_impl(nurse, patient);
}

}  // namespace lifetime
}  // namespace siconos::pybind11_utils

namespace pybind11::detail {

template <std::size_t Nurse, std::size_t Patient>
struct process_attribute<siconos::pybind11_utils::keep_alive_with_object<Nurse, Patient>>
    : public process_attribute_default<
          siconos::pybind11_utils::keep_alive_with_object<Nurse, Patient>> {
  // after the call: the object of a constructor exists only then (py::keep_alive works
  // in precall for two arguments)
  static void postcall(function_call& call, handle ret) {
    // postcall is also called when the arguments did not match this overload
    if (ret.ptr() == PYBIND11_TRY_NEXT_OVERLOAD) return;
    auto get_arg = [&](std::size_t n) -> handle {
      if (n == 0) return ret;
      if (n == 1 && call.init_self) return call.init_self;
      if (n <= call.args.size()) return call.args[n - 1];
      return handle();
    };
    siconos::pybind11_utils::lifetime::keep_alive(get_arg(Nurse), get_arg(Patient),
                                                  Nurse == 1 && call.init_self);
  }
};

}  // namespace pybind11::detail

#endif
