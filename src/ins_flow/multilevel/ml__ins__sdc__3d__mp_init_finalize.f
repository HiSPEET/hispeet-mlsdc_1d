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

!> summary:  SDC residual for incompressible flow
!> author:   Erik Pfister
!> date:     2026/05/08
!===============================================================================

submodule(ML__INS__SDC__3D) MP_Init_Finalize
  use Constants
  use INS__Flow_Characteristics__3D

contains

  !-----------------------------------------------------------------------------
  !> Print divergence of a physical mesh state during SDC initialization.

  subroutine PrintInitDivergence(this, u, l, t, stage)
    class(ML_INS_SDC_Method_3D), intent(in) :: this
    class(MeshVariable_3D), intent(in) :: u
    integer, intent(in) :: l
    real(RNP), intent(in) :: t
    character(len=*), intent(in) :: stage

    type(INS_FlowCharacteristics_3D), save :: flow_char

    if (.not. this % transfer_divergence_diagnostics) return

    call flow_char % Evaluate( ins_op = this % ins_op(l) &
                             , t      = t                &
                             , u      = u % val          )
    if (this % ins_op(l) % mesh % part == 0) then
      !$omp master
      write(*,'(A,1X,A,1X,A,I0,1X,A,ES24.16)') &
        '#INIT_DIV#', trim(stage), 'level=', l, 'div_v=', flow_char % div_v
      !$omp end master
    end if

  end subroutine PrintInitDivergence

  !-----------------------------------------------------------------------------
  !> Initialize spacetime SDC data from physical state

  module subroutine SDC_InitStep         &
    ( this, t, dt, u, u0, u_sdc, f_s_sdc &
    , mu_sdc, nu_sdc, bv_x_sdc, bv_u_sdc )

    class(ML_INS_SDC_Method_3D), intent(in) :: this
    !< ML SDC method
    
    real(RNP), intent(in) :: t
    !< start time

    real(RNP), intent(in) :: dt
    !< full step size

    class(ML_MeshVariable_3D), intent(in) :: u
    !< physical state

    class(ML_MeshVariable_3D), intent(inout) :: u0
    !< physical state

    class(ML_SpacetimeVariable_3D), intent(inout) :: u_sdc
    !< SDC solution

    class(ML_SpacetimeVariable_3D), intent(inout) :: f_s_sdc 
    !< source RHS

    class(ML_SpacetimeVariable_3D), intent(inout) :: mu_sdc
    !< bulk viscosity

    class(ML_SpacetimeVariable_3D), intent(inout) :: nu_sdc 
    !< shear viscosity

    class(ML_SpacetimeBoundaryVariable_3D), intent(inout) :: bv_x_sdc
    !< x boundary values

    class(ML_SpacetimeBoundaryVariable_3D), intent(inout) :: bv_u_sdc
    !< u boundary values

    integer :: l, m, n, b
    integer :: l_top, po_t
    real(RNP), allocatable :: t_col(:)

    l_top = size(u_sdc % level)

    do l = 1, l_top

      po_t = this % ml_op_u % po_t(l)

      allocate(t_col(0:po_t))

      t_col = this % ml_op_u % sdc(l) % CollocationPoints(t, dt)

      ! Initialize physical left-boundary state ..........................

      call PrintInitDivergence( &
        this, u % level(l), l, t, 'physical_before_copy')

      u0 % level(l) % val = u % level(l) % val

      call PrintInitDivergence(this, u0 % level(l), l, t, 'u0_after_copy')

      ! Initialize spacetime solution ....................................

      do n = 1, u_sdc % level(l) % ne_t
        do m = 0, po_t
          u_sdc % level(l) % var(m,n) % val = u0 % level(l) % val
        end do
      end do

      ! External source terms ............................................

      do n = 1, u_sdc % level(l) % ne_t
        do m = 0, po_t

          call this % problem % GetExternalSources(          &
            this % ml_op_u % sem(l) % metrics % x,           &
            t_col(m),                                        &
            f_s_sdc % level(l) % var(m,n) % val(:,:,:,:,1:3))

        end do
      end do

      ! Viscosity fields .................................................

      if (this % ins_op(l) % HasVariableViscosity()) then

        do n = 1, u_sdc % level(l) % ne_t
          do m = 0, po_t

            call this % ins_op(l) % GetVariableViscosity(  &
              t_col(m),                                    &
              u_sdc  % level(l) % var(m,n) % val,          &
              mu_sdc % level(l) % var(m,n) % val(:,:,:,:,1), &
              nu_sdc % level(l) % var(m,n) % val(:,:,:,:,1))

          end do
        end do

      else

        do n = 1, mu_sdc % level(l) % ne_t
          do m = 0, po_t
            mu_sdc % level(l) % var(m,n) % val = &
              this % ins_op(l) % mu_0
          end do
        end do

        do n = 1, nu_sdc % level(l) % ne_t
          do m = 0, po_t
            nu_sdc % level(l) % var(m,n) % val = &
              this % ins_op(l) % nu_0
          end do
        end do

      end if

      ! Boundary coordinates and values ..................................

      do m = 0, po_t
        do b = 1, this % ml_op_u % sem(l) % mesh % n_bound

          call bv_x_sdc % level(l) % var(b,m) % Extract( &
            this % ml_op_u % sem(l) % metrics % x)

          select case (this % problem % bc_v(b))

          case ('D')

            call this % problem % GetBoundaryValues(      &
              b,                                          &
              bv_x_sdc % level(l) % var(b,m) % val,       &
              t_col(m),                                   &
              bv_u_sdc % level(l) % var(b,m) % val)

          case default

            bv_u_sdc % level(l) % var(b,m) % val = ZERO

          end select

        end do
      end do

      deallocate(t_col)

    end do

  end subroutine SDC_InitStep

  !-----------------------------------------------------------------------------
  !> Extract physical end state from converged spacetime SDC solution

  module subroutine SDC_FinalizeStep(this, u_sdc, u)

    class(ML_INS_SDC_Method_3D), intent(in) :: this
    !< ML SDC method

    class(ML_SpacetimeVariable_3D), intent(in) :: u_sdc
    !< SDC solution

    class(ML_MeshVariable_3D), intent(inout) :: u
    !< physical state

    integer :: l
    integer :: m
    integer :: n
    integer :: l_top

    l_top = size(u_sdc % level)

    do l = 1, l_top

      ! The final collocation node is the physical right endpoint
      ! for both GLL and Radau-right nodes.
      m = this % ml_op_u % po_t(l)
      n = u_sdc % level(l) % ne_t

      u % level(l) % val = &
        u_sdc % level(l) % var(m,n) % val

    end do

  end subroutine SDC_FinalizeStep

end submodule MP_Init_Finalize
