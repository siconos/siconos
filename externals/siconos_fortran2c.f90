! Siconos is a program dedicated to modeling, simulation and control
! of non smooth dynamical systems.
!
! SPDX-FileCopyrightText: INRIA
! SPDX-License-Identifier: Apache-2.0
!

!> \file siconos_fortran2c.f90
!> A module used to wrap odepack functions with iso_c_binding stuff.
!> The bindings of ql0001 and n2qn1 (not open source) are in siconos_fortran2c_optim.f90.

module siconos_fortran2c

  use, intrinsic :: iso_c_binding
  implicit none
  private

  public :: dlsodar2c, hem52c
  
contains
    
  subroutine dlsodar2c(C_F, NEQ, Y, T, TOUT, ITOL, RTOL, ATOL, ISTATE, RWORK, LRW, IWORK, LIW,&
       C_JAC, JT, C_G, NG, JROOT) bind(c, name="lsodar")

    type(c_funptr), value :: C_F, C_G, C_JAC

    integer(c_int), intent(inout) :: NEQ
    real(c_double), intent(inout) :: Y(NEQ)
    real(c_double), intent(inout) :: T
    real(c_double), intent(inout) :: TOUT
    integer(c_int), intent(inout) :: ITOL
    integer(c_double), intent(inout), target :: RTOL, ATOL
    integer(c_size_t), intent(in) :: JT
    integer(c_int), intent(inout) :: ISTATE
    integer(c_int), intent(inout) :: LRW, LIW, NG
    real(c_double), intent(inout), target :: RWORK
    integer(c_int), intent(inout), target :: IWORK
    integer(c_int), intent(inout), target :: JROOT
    procedure(), pointer :: F_F, F_JAC, F_G
    integer :: ITASK = 1 ! for normal computation of output values of y at t = TOUT.
    integer :: IOPT = 0 ! means no optional inputs are being used
    call C_F_PROCPOINTER ( CPTR = C_F, FPTR = F_F )
    call C_F_PROCPOINTER ( CPTR = C_JAC, FPTR = F_JAC )
    call C_F_PROCPOINTER ( CPTR = C_G, FPTR = F_G )
    
    call DLSODAR(F_F, NEQ, Y, T, TOUT, ITOL, RTOL, ATOL, ITASK, ISTATE, IOPT, RWORK, LRW, IWORK, LIW, F_JAC, JT, F_G, NG, JROOT)
    
  endsubroutine dlsodar2c

  subroutine hem52c(NQ,NV,NU,NL,C_FPROB,T,Q,V,U,A,RLAM,TEND,H,RTOL,ATOL,ITOL,C_SOLOUT,IOUT,WK,LWK,IWK,&
       LIWK,IDID) bind(c, name="hem5")

    integer(c_long), intent(inout) :: NQ, NV, NU, NL
    type(c_funptr), value :: C_FPROB, C_SOLOUT
    real(c_double), intent(inout), target :: Q(NQ), V(NV), U(NU), A(NV), RLAM(NL)
    real(c_double), intent(inout) :: T, TEND, H
    real(c_double), intent(inout), target :: RTOL(1), ATOL(1)
    integer(c_long), intent(inout) :: ITOL, IOUT
    integer(c_long), intent(inout) :: LWK, LIWK
    real(c_double), intent(inout), target :: WK(LWK)
    integer(c_long), intent(inout), target :: IWK(LIWK)
    integer(c_long), intent(inout) :: IDID
    
    procedure(), pointer :: F_FPROB, F_SOLOUT
    
    call C_F_PROCPOINTER ( CPTR = C_FPROB, FPTR = F_FPROB)
    call C_F_PROCPOINTER ( CPTR = C_SOLOUT, FPTR = F_SOLOUT)

    call hem5(NQ,NV,NU,NL,F_FPROB,T,Q,V,U,A,RLAM,TEND,H,RTOL,ATOL,ITOL,F_SOLOUT,IOUT,WK,LWK,IWK,LIWK,IDID)
    
  end subroutine hem52c


  
end module
