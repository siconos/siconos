! Siconos is a program dedicated to modeling, simulation and control
! of non smooth dynamical systems.
!
! SPDX-FileCopyrightText: INRIA
! SPDX-License-Identifier: Apache-2.0
!

!> \file siconos_fortran2c_optim.f90
!> iso_c_binding wrappers of the optimization routines of externals/optim_misc:
!> ql0001 (LCP_QP, LCP_NSQP) and n2qn1 (qnb.f, distance computations of mechanics/occ
!> and mechanisms). Their licenses are not open source (externals/optim_misc/copyright):
!> compiled only with WITH_NONFREE_EXTERNALS=ON.

module siconos_fortran2c_optim

  use, intrinsic :: iso_c_binding
  implicit none
  private

  public :: ql00012c, n2qn12c

contains

  subroutine n2qn12c (n, x, f, g, dxmin, df1, epsabs,mode, binf, bsup, iz, rz) bind(c, name="n2qn1")
    !! Note FP: since there are no comments in qnb.f, which is a full F77 file, it's quite hard to guess properly all the intent/types. This probably needs to
    !! be reviewed and check properly.
    integer(c_int), intent(in) :: n
    real(c_double), intent(inout) :: x(n)
    real(c_double), intent(inout) :: f
    real(c_double), intent(inout) :: g(n)
    real(c_double), intent(inout) :: dxmin(n)
    real(c_double), intent(inout) :: df1
    real(c_double), intent(inout) :: epsabs
    integer(c_int), intent(inout) :: mode
    real(c_double), intent(in) :: binf(n), bsup(n)
    integer(c_int), intent(inout), target :: iz(29)
    real(c_double), intent(inout) :: rz(45)

    integer :: imp = 3!!0
    integer :: io = 16
    integer :: iter = 500
    logical :: reverse = .true.
    integer :: nsim = 3*500
    call n2qn1(n, x, f, g, dxmin, df1, epsabs, imp, io, mode, iter, nsim, binf, bsup, iz, rz, reverse)

  end subroutine n2qn12c

  subroutine ql00012c(m,me,mmax,n,nmax,mnn,c,d,a,b,xl,xu,x,u,iout,ifail,iprint,war,lwar,iwar,liwar,eps) bind(c, name="ql0001")

    integer(c_long), intent(inout) :: m, me, mmax, n, nmax, mnn
    real(c_double), intent(inout), target :: c(nmax, n), d(n), a(mmax, n), b(mmax)
    real(c_double), intent(inout), target :: xl(n), xu(n), x(n), u(mnn)
    integer(c_long), intent(inout) :: iout, ifail, iprint, lwar, liwar
    real(c_double), intent(inout), target :: war(lwar)
    integer(c_long), intent(inout), target :: iwar(liwar)
    real(c_double), intent(inout) :: eps

    call ql0001(m,me,mmax,n,nmax,mnn,c,d,a,b,xl,xu,x,u,iout,ifail,iprint,war,lwar,iwar,liwar,eps)
    
  endsubroutine ql00012c

end module
