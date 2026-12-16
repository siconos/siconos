# Numerics framework: solver registry, error codes, generic NSGS

Infrastructure shared by the problem classes of numerics: how solvers are registered and found
(`numerics/src/utils/solver_registry.{h,c}`), the error codes and check macros
(`numerics/src/utils/numerics_errors.{h,c}`), and the generic Gauss–Seidel loop
(`numerics/src/NonSmoothSolvers/nsgs_generic.h`, `nsgs_local_problem.{h,c}`). The last section
lists the refactoring proposals of November 2026 and what became of them.

Contents:

- [Solver registry](#solver-registry)
- [Error codes and check macros](#error-codes)
- [Generic NSGS](#generic-nsgs)
- [Refactoring proposals (2026-11)](#refactoring-proposals)

<a id="solver-registry"></a>

## Solver registry

### Registration

Each solver registers itself from its own source file; no central table lists the solvers:

```c
REGISTER_SOLVER(SICONOS_FRICTION_3D_NSGS, "FC3D_NSGS", "Nonsmooth Gauss-Seidel",
                init_fn, fc3d_nsgs, free_fn, error_fn, fc3d_nsgs_set_default,
                1000, 1e-4, false);                 /* max_iter, tol, is_local_solver */
REGISTER_SOLVER_3VAR(...)                            /* solve(problem, r, u, v, ...): GFC3D */
```

The macro defines a function with `__attribute__((constructor, used))` that calls
`solver_registry_register` with a static `SolverEntry` when the library is loaded. An entry holds
the id, the name used by `solver_options_create_by_name`, a description, the `init`, `solve` (or
`solve3`), `free`, `error` and `set_default` functions, the default `max_iter` and `tol`,
`is_local_solver` (a solver usable inside NSGS for one block) and `has_3var`. At most
`SOLVER_REGISTRY_MAX` = 256 entries. 151 registrations in 124 files (2026-12-15).

**Ids must be unique.** A duplicate id only prints a line on stderr, and
`solver_options_create(id)` then silently returns the options of the other solver. Before
choosing a new id, check the free ranges with `solver_registry_lookup`.

### Lookup and options

```c
const SolverEntry* solver_registry_lookup(solver_id_t id);
const SolverEntry* solver_registry_lookup_by_name(const char* name);
const SolverEntry** solver_registry_get_all(size_t* count);
size_t solver_registry_count(void);
int  solver_registry_exists(solver_id_t id);
void solver_registry_print(void);
```

`solver_options_create(id)` and `solver_options_create_by_name(name)` (`core/SolverOptions.c`)
take the defaults of the entry (`max_iter`, `tol`, then `set_default`), so a solver's defaults
are written once, next to the solver.

### Drivers

The drivers of FC2D, FC3D, rolling FC2D/FC3D, cohesive FC3D and PLASTICITY_2D dispatch through the
registry: `solver_registry_lookup(options->solverId)`, checks (`NUMERICS_ERR_INVALID_SOLVER` when
the id is unknown or has no `solve`), then `solver->solve(...)`. `fc3d_driver.c` also provides
`fc3d_solver_options_create` (rejects local solvers) and `fc3d_list_available_solvers`. The
other drivers (GFC3D, LCP, MLCP, …) still use a `switch` on the id. `core/generic_driver_template.h`
(`GENERIC_DRIVER_IMPLEMENTATION(prefix, ProblemType, z, w)`) would generate such a driver with
its `*_solver_options_create` and `*_list_available_solvers`; no driver uses it yet.

<a id="error-codes"></a>

## Error codes and check macros

`numerics_errors.h` defines `NumericsError`; `numerics_error_string(err)` gives its message
(also exposed to Python, `numerics_errors_pybind11.h`):

| range | codes |
|---|---|
| 0 | `NUMERICS_OK` |
| −1 … −7, general | `NULL_POINTER`, `INVALID_ARGUMENT`, `INVALID_OPTION`, `INVALID_SOLVER`, `NOT_IMPLEMENTED`, `MEMORY`, `FILE_IO` |
| −20 … −25, solver | `MAX_ITER`, `DIVERGENCE`, `STAGNATION`, `LINEAR_SOLVER`, `LOCAL_SOLVER`, `PROJECTION` |
| −40 … −43, problem | `INFEASIBLE`, `UNBOUNDED`, `ILL_CONDITIONED`, `SINGULAR_MATRIX` |
| −99 | `UNKNOWN` |

(all `NUMERICS_ERR_*`). Solvers still return `info` = 0 (solved) / 1 (not solved) to their
callers; the negative codes are returned by drivers and checks on the arguments.

Macros, each logging `[ERROR] file:line (function) - type: message` through `numerics_log_error`
before returning the code (`numerics_log_warning`, `numerics_log_info` for the other levels):

- `CHECK_NULL(ptr)`, `CHECK_ZERO(v)`, `CHECK_COND(cond, err, msg)`, `CHECK_ARG(cond, msg)`
  (`INVALID_ARGUMENT`), `CHECK_OPTIONS(opts)`, `CHECK_DIMENSION(dim, expected)`,
  `CHECK_MATRIX(M)`, `CHECK_ALLOC(ptr)`, `CHECK_MAX_ITER(iter, max_iter)`,
  `CHECK_CONVERGENCE(error, tol, iter)` (warning only);
- the `NUMERICS_CHECK*` variants (`NUMERICS_CHECK(cond, err, fmt, ...)`, `_NULL`, `_SOLVER`,
  `_IPARAM`, `_DPARAM`, `_CONVERGENCE`, `_ITER`) with a formatted message.

Used in the registry-based drivers, the problem constructors and checks (FC2D/FC3D/GFC3D
problems, AVI, cohesive, mixed problems, plasticity). Older code calls `numerics_error`
(`tools/numerics_verbose.c`: prints, returns `NUMERICS_ERR_INVALID_ARGUMENT`) or the fatal path
of `core/sn_error_handling.c` (longjmp to the caller's handler, abort without one). New code:
return a code with the macros.

<a id="generic-nsgs"></a>

## Generic NSGS

### Loop

`nsgs_generic.h` (header only) runs the Gauss–Seidel loop over blocks for any problem that
provides callbacks in an `NSGSLocalToolkit`; `NSGSProblemData` holds the common data (number of
blocks, block size, q, M). Terms: *block* (a contact, an element), `var_z` the primal unknown
(reaction, stress), `var_x` the dual one (velocity, strain rate). Callbacks:

| callback | role |
|---|---|
| `update_local_problem` | build the local problem of a block from the current `var_z` |
| `solve_local` | solve it (local solver from the internal `SolverOptions`) |
| `copy_local`, `incremental_error` | warm start of the local unknown, squared change of a block |
| `accept_local` | write the local solution back (or filter it) |
| `compute_error` | full error of the problem |
| `alloc_freezing`, `alloc_shuffled` | optional; NULL uses the defaults |

The loop provides relaxation, shuffling (once or every sweep), freezing of converged blocks, a
cheap incremental error per sweep, scheduled full-error checks with loose local solves and
adaptation of the tolerance (`nsgs_check_convergence_with_full_error`,
`nsgs_early_tolerance_adapt`), and `NM_SPARSE` diagonal blocks extracted once
(`nsgs_generic_extract_diagonal_blocks`). `nsgs_generic_driver.h` wraps it for problems that
only give five functions (`NSGSProblemCallbacks`, `nsgs_driver`).

Users: `fc3d_nsgs_generic` (`fc3d_nsgs_generic_adapter.c`, not the default `FC3D_NSGS`; used by
the comparison tests `test_nsgs_debug*`, `test_simple_compare`) and `PLASTICITY_2D_NSGS_GENERIC`
(`plasticity_2d_nsgs_generic_adapter.c`). `fc3d_nsgs`, the rolling and cohesive NSGS keep their
own loops (the cohesive one uses the small helpers `nsgs_relaxation`, `nsgs_light_error_squared`) (`fc3d_nsgs.c`; GFC3D_NSGS reuses it through hooks, see
[GLOBAL_FRICTION_CONTACT.md](GLOBAL_FRICTION_CONTACT.md#nsgs-velocity)).

### One sweep, and the first design

`nsgs_solve` makes one pass per sweep, as `fc3d_nsgs`: for each non-frozen block, copy, solve,
relax, compute the block's squared change and squared norm, decide freezing at once (from the
10th sweep, against the norm of the previous sweep), accept, accumulate; error =
sqrt(Σ changes) / ‖var_z‖. Small vectors (block size ≤ 5) are copied by loops, not BLAS.

The first design, kept as `nsgs_solve_4stage` for comparison, did four passes (solve all
blocks; error from a difference vector; freezing; statistics). It did not reproduce
`fc3d_nsgs`: freezing took effect one sweep later and used the current norm, so iterates and
iteration counts differed; it also allocated `var_z_old` and the difference vector and called
BLAS on 3-vectors. The single-pass version fixed both; at the time it passed 124/125 of
`TEST_NSGS_COLLECTION_1` (as `fc3d_nsgs`) and 16/22 of collection 3 (13 before).
`test_nsgs_compare`, `test_nsgs_detailed_compare`, `test_nsgs_performance` and
`test_nsgs_profile` (with `nsgs_generic_instrumented.h`) compare it with `fc3d_nsgs`; they are
commented out in `numerics_tests.cmake` (large data, run by hand).

### Local problems

`nsgs_local_problem.{h,c}` is a uniform handle on one block's local problem:
`nsgs_local_problem_create(problem, block, ops)`, `_update(local, global_sol)`,
`_set_solver(local, name)` (looked up with `solver_registry_lookup_by_name`; any entry with
`is_local_solver`), `_solve`, `_free`, with operation tables `nsgs_fc3d_local_ops`,
`nsgs_fc2d_local_ops`, `nsgs_rfc3d_local_ops`, `nsgs_plasticity_2d_local_ops`
(`NSGSLocalProblemType`: FC3D, FC2D, RFC3D, RFC2D, PLASTICITY_2D, MC3D). No solver uses it yet:
the NSGS loops build their local problems themselves (for `NM_SPARSE` M, once, see CLAUDE.md /
`fc3d_local_problem_tools.c`).

### Possible extensions

Adapters for FC2D and rolling FC3D; an OpenMP sweep over independent blocks; selection of the
local solver from the problem; `fc3d_nsgs` itself on `nsgs_solve` once the overhead of the
callbacks is measured on the FCLIB collections.

<a id="refactoring-proposals"></a>

## Refactoring proposals (2026-11)

| proposal | status (2026-12-15) |
|---|---|
| 1. Solver registry instead of `switch` statements in drivers | done for FC2D, FC3D, rolling, cohesive, PLASTICITY_2D drivers and for `solver_options_create`; GFC3D, LCP, MLCP, … still `switch` |
| 2. Unified local-problem interface | `nsgs_local_problem.{h,c}` written, not used |
| 3. Error codes and check macros | done (`numerics_errors.h`), adopted in drivers and constructors |
| 4. Scope-based cleanup (`__attribute__((cleanup))`: `AUTO_FREE`, `AUTO_SOLVER_OPTIONS`) | not done; would need MSVC care. The ownership rules of `*_new`/`*_free` (CLAUDE.md §8) come first |
| 5. Generic NSGS (strategy pattern) | `nsgs_generic.h`, see [Generic NSGS](#generic-nsgs) |
| 6. Interned solver names | dropped: names are only compared when options are created by name |
| 7. Simpler vector operations | done differently: `NV_copy`, `NV_axpy`, `NV_axpby`, `NV_scal`, `NV_dot`, `NV_nrm2`, `NV_iamax` in `NumericsVector.h` (int sizes, BLAS level 1) |
| 8. Test framework without boilerplate | not done; the test collections (`*_test_collection.c.in`) cover the repeated cases |
