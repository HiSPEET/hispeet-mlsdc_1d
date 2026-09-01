!------------------------------------------------------------------------------!
! This file is part of HiSPEET: High-order Spectral Element Techniques         !
!                                                                              !
! Copyright (C) 2026 by the HiSPEET authors and the                            !
! Chair of Fluid Mechanics, TU Dresden, 01062 Dresden, Germany                 !
!                                                                              !
! HiSPEET is free software: you can redistribute it and/or modify              !
! it under the terms of the GNU General Public License as published by         !
! the Free Software Foundation, either version 3 of the License, or            !
! (at your option) any later version.                                          !
!                                                                              !
! HiSPEET is distributed in the hope that it will be useful,                   !
! but WITHOUT ANY WARRANTY; without even the implied warranty of               !
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.                         !
! See the GNU General Public License for more details.                         !
!                                                                              !
! You should have received a copy of the GNU General Public License            !
! along with HiSPEET. If not, see <http://www.gnu.org/licenses/>.              !
!------------------------------------------------------------------------------!

!> summary:  Implementation of the INS SDC Euler Predictor
!> author:   Erik Pfister
!> date:     2026/06/16
!===============================================================================

submodule (ML__INS__SDC__3D) MP_Predictor

  use Kind_Parameters
  use Constants
  use Array_Assignments
  use INS__Integrator__3D
  use INS__Integrator__Euler__3D

  implicit none

contains

  module subroutine SDC_Predictor( this, l, t, dt, u0, u_sdc )

    class(ML_INS_SDC_Method_3D), intent(in) :: this
    integer, intent(in) :: l

    real(RNP), intent(in) :: t
    real(RNP), intent(in) :: dt

    class(MeshVariable_3D), intent(in) :: u0

    class(SpacetimeVariable_3D), intent(inout) :: u_sdc

    real(RNP), allocatable :: t_col(:)
    real(RNP), allocatable :: dt_col(:)
    real(RNP), allocatable :: w(:,:,:,:,:)
    real(RNP), allocatable :: mu(:,:,:,:)
    real(RNP), allocatable :: nu(:,:,:,:)

    integer :: m, np, po, n_sub, po_t
    real(RNP) :: t_m

    type(INS_Integrator_Euler_3D) :: ins_ti
    type(INS_Integrator_Euler_Options_3D) :: ins_ti_euler_opt

    associate( sdc     => this % ml_op_u % sdc(l)        &
             , sem     => this % ml_op_u % sem(l)        &
             , mesh    => this % ml_op_u % sem(l) % mesh &
             , problem => this % problem                 &
             , ins_op  => this % ins_op(l)               )

      po   = ins_op % eop_u % po
      np   = po + 1
      po_t = this % ml_op_u % po_t(l)

      allocate(t_col(0:po_t))
      allocate(dt_col(0:po_t))

      t_col = sdc % CollocationPoints(t, dt)

      dt_col(0) = t_col(0) - t
      do m = 1, po_t
        dt_col(m) = t_col(m) - t_col(m-1)
      end do

      ! Euler predictor integrator
      ins_ti = INS_Integrator_Euler_3D(problem, ins_op, ins_ti_euler_opt)

      allocate(w(np,np,np,mesh%n_elem,4),source=ZERO)
      allocate(mu(np,np,np,mesh%n_elem), source=ins_op % mu_0)
      allocate(nu(np,np,np,mesh%n_elem), source=ins_op % nu_0)

      ! Predictor always starts from the physical initial state.
      call SetArray(w(:,:,:,:,:),u0 % val(:,:,:,:,:),multi=.true.)

      do m = 0, po_t

        ! For GLL, m=0 is the fixed initial value.
        if (sdc % nodes /= 'RR' .and. m == 0) cycle

        if (m == 0) then
          t_m = t
        else
          t_m = t_col(m-1)
        end if

        call ins_ti % TimeStep(t_m, dt_col(m), mu, nu, w)

        call SetArray(u_sdc % var(m,1) % val(:,:,:,:,:), &
                      w(:,:,:,:,:),multi=.true.)

      end do

      deallocate(w)
      deallocate(mu,nu)
      deallocate(t_col,dt_col)

    end associate

  end subroutine SDC_Predictor

end submodule MP_Predictor
