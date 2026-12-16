# SPDX-FileCopyrightText: INRIA
#
# SPDX-License-Identifier: Apache-2.0
#
# Siconos is a program dedicated to modeling, simulation and control
# of non smooth dynamical systems.

import siconos.numerics as sn
from siconos.nonsmooth_formulations import (
    FrictionContact,
    GlobalFrictionContact,
    GlobalRollingFrictionContact,
)

# from siconos.numerics import \
#     FrictionContactProblem,\
#     GlobalFrictionContactProblem,\
#     GlobalRollingFrictionContactProblem

try:
    import siconos.fclib as F

    has_fclib = True
except ImportError:
    has_fclib = False
    print("No module named siconos.fclib.")

import os
import random

import h5py


class FrictionContactTraceParams:
    def __init__(
        self,
        dump_itermax=10,
        dump_probability=None,
        fileName="filename",
        title="title",
        description="description",
        mathInfo="mathInfo",
    ):
        self._dump_itermax = dump_itermax
        self._dump_probability = dump_probability
        self._fileName = fileName
        self._title = title
        self._description = description
        self._mathInfo = mathInfo

    def display(self):
        print("title", self._title)


class FrictionContactTrace(FrictionContact):
    def __init__(self, dim, solver_id, params=None, nsds=None):
        if params is None:
            self._params = FrictionContactTraceParams()
        else:
            self._params = params
        proba = params._dump_probability
        maxiter = params._dump_itermax
        if proba is not None:
            self._proba = 1.0 - proba
            self.condition = self.random_condition
        if maxiter is not None:
            self._maxiter = maxiter
            if proba is None:
                self.condition = self.maxiter_condition
            else:
                self.condition = self.random_and_maxiter_condition
        self._counter = 0
        self._stepcounter = 0
        self._nsds = nsds
        super().__init__(dim, solver_id)

    def maxiter_condition(self, SO):
        return SO.iparam[sn.params.SICONOS_IPARAM_ITER_DONE] >= self._maxiter

    def random_condition(self, SO):
        return random.random() > self._proba

    def random_and_maxiter_condition(self, SO):
        return self.maxiter_condition(SO) and self.random_condition(SO)

    def compute(self, time):
        info = 0
        self.setKeepLambdaAndYState(False)
        cont = self.preCompute(time)

        if not cont:
            return 0

        if self.indexSetLevel() == 999:
            return 0

        self.updateMu()

        if self.getSizeOutput() != 0:
            #            M = BlockCSRMatrix()
            # M.fillW(model.nonSmoothDynamicalSystem().topology().indexSet(1))
            # M.convert()

            #            H = BlockCSRMatrix()

            # t = GlobalFrictionContactProblem()

            # t.M = M.getNumericsMatSparse()

            w_backup = self.w().copy()
            z_backup = self.z().copy()
            SO = self.numericsSolverOptions()
            fclib_written = False
            if self.condition(SO) and has_fclib:
                # problem = self.getNumericsProblemPtr()
                # print(problem, type(problem))

                problem = self.frictionContactProblemPtr()
                # print(problem, type(problem))
                solver_maxiter = SO.iparam[sn.params.SICONOS_IPARAM_MAX_ITER]
                n_format_string = len(str(solver_maxiter))
                format_string = "{0}-i{1:0" + str(n_format_string) + "d}-{2}-{3}.hdf5"
                filename = format_string.format(
                    self._params._fileName,
                    SO.iparam[sn.params.SICONOS_IPARAM_ITER_DONE],
                    problem.numberOfContacts,
                    self._counter,
                )

                print("filename =", filename)
                if os.path.exists(filename):
                    os.remove(filename)
                    print(
                        "WARNING: file "
                        + filename
                        + " was existing and has been replaced"
                    )

                self._counter += 1
                sn.frictionContact_fclib_write(
                    problem,
                    self._params._title,
                    self._params._description,
                    self._params._mathInfo,
                    filename,
                    -1,
                )
                guess = F.fclib_solution()
                guess.u = w_backup
                guess.r = z_backup
                F.fclib_write_guesses(1, guess, filename)

                with h5py.File(filename, "r+") as fclib_file:
                    attrs = fclib_file["fclib_local"]["info"].attrs
                    attrs.create(
                        "numberOfInvolvedDS",
                        self._nsds.topology().numberOfInvolvedDS(1),
                    )

                fclib_written = True

            info = self.solve()

            if fclib_written:
                solution = F.fclib_solution()
                solution.u = self.w()
                solution.z = self.z()
                F.fclib_write_solution(solution, filename)

            self.postCompute()

        return info


class GlobalFrictionContactTraceParams:
    def __init__(
        self,
        dump_itermax=10,
        dump_probability=None,
        fileName="filename",
        title="title",
        description="description",
        mathInfo="mathInfo",
    ):
        self._dump_itermax = dump_itermax
        self._dump_probability = dump_probability
        self._fileName = fileName
        self._title = title
        self._description = description
        self._mathInfo = mathInfo

    def display(self):
        print("title", self._title)


def _with_siconos_version(description):
    """description followed by the Siconos version and the git commit of its build"""
    import siconos

    git = getattr(siconos, "git_version", "") or "unknown"
    return f"{description.rstrip()}\nSiconos {siconos.version}, git {git}\n"


class GlobalFrictionContactTrace(GlobalFrictionContact):
    """GlobalFrictionContact that dumps its problems in FCLIB files.

    The dump is done in C++ (GlobalFrictionContact.setProblemDump, Siconos built with
    WITH_FCLIB): a python override of compute is not called by the simulation. A problem is
    written when the solver needed at least params._dump_itermax iterations (None: every
    problem) and, if params._dump_probability is not None, with that probability, in
    <fileName>-ndof-<n>-nc-<nc>-<count>.hdf5 (directory created if needed) with the initial
    guess and the solution. The FCLIB description ends with the Siconos version and git commit (siconos.git_version).
    """

    def __init__(self, dim, solver_id, params=None, nsds=None):
        super().__init__(dim, solver_id)
        if params is None:
            params = GlobalFrictionContactTraceParams()
        self._params = params
        self._nsds = nsds
        # the C++ dump does not create the directory of fileName
        directory = os.path.dirname(params._fileName)
        if directory:
            os.makedirs(directory, exist_ok=True)
        self.setProblemDump(
            params._fileName,
            min_iterations=params._dump_itermax or 0,
            probability=(
                1.0 if params._dump_probability is None else params._dump_probability
            ),
            title=params._title,
            description=_with_siconos_version(params._description),
            math_info=params._mathInfo,
        )


class GlobalRollingFrictionContactTrace(GlobalRollingFrictionContact):
    def __init__(self, dim, solver_id, params=None, nsds=None):
        if params is None:
            self._params = GlobalFrictionContactTraceParams()
        else:
            self._params = params
        proba = params._dump_probability
        maxiter = params._dump_itermax
        if proba is not None:
            self._proba = 1.0 - proba
            self.condition = self.random_condition
        if maxiter is not None:
            self._maxiter = maxiter
            if proba is None:
                self.condition = self.maxiter_condition
            else:
                self.condition = self.random_and_maxiter_condition
        self._counter = 0
        self._stepcounter = 0
        self._nsds = nsds
        super().__init__(dim, solver_id)

    def maxiter_condition(self, SO):
        return SO.iparam[sn.params.SICONOS_IPARAM_ITER_DONE] >= self._maxiter

    def random_condition(self, SO):
        return random.random() > self._proba

    def random_and_maxiter_condition(self, SO):
        return self.maxiter_condition(SO) and self.random_condition(SO)

    def compute(self, time):
        info = 0

        cont = self.preCompute(time)

        if not cont:
            return 0

        if self.indexSetLevel() == 999:
            return 0

        self.updateMu()
        self.updateMur()

        w_backup = self.w().copy()
        z_backup = self.z().copy()
        SO = self.numericsSolverOptions()

        info = self.solve()
        problem = self.globalRollingFrictionContactProblemPtr()
        if problem.numberOfContacts > 0 and self.condition(SO) and has_fclib:
            # if True:
            # problem = self.getNumericsProblemPtr()
            # print(problem, type(problem))

            # solver_maxiter = SO.iparam[0]
            # n_format_string = len(str(solver_maxiter))
            format_string = "{0}-ndof-{1}-nc-{2}-{3}.hdf5"

            filename = format_string.format(
                self._params._fileName,
                problem.q.shape[0],
                problem.numberOfContacts,
                self._counter,
            )
            print(filename)
            if os.path.exists(filename):
                os.remove(filename)
                print(
                    "WARNING: file " + filename + " was existing and has been replaced"
                )

            self._counter += 1

            print(type(problem))

            sn.globalRollingFrictionContact_fclib_write(
                problem,
                self._params._title,
                self._params._description,
                self._params._mathInfo,
                filename,
            )
            guess = F.fclib_solution()
            guess.u = w_backup
            guess.r = z_backup
            F.fclib_write_guesses(1, guess, filename)

            solution = F.fclib_solution()
            solution.u = self.w()
            solution.z = self.z()
            F.fclib_write_solution(solution, filename)

        self.postCompute()

        return info
