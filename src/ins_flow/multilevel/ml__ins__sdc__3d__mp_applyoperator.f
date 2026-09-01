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

!> summary:  SDC operator for incompressible flow
!> author:   Erik Pfister
!> date:     2026/05/04
!===============================================================================

submodule (ML__INS__SDC__3D) MP_ApplyOperator
  
  use Kind_Parameters
  use Constants
  use Array_Assignments

  use Trace_Operators__3D
  use TPO__Div__3D,  only: TPO_Div
  use TPO__Grad__3D, only: TPO_Grad
  implicit none

contains

  !-----------------------------------------------------------------------------
  !> SDC operator for incompressible flow
  !>
  !> Skipping `bv` yields the homogeneous operator???????????????????????

  module subroutine SDC_ApplyOperator( this, l, t, dt, bv_sdc, mu_sdc &
                                     , nu_sdc, u_sdc, u0, r_sdc       )

    ! arguments ................................................................

    class(ML_INS_SDC_Method_3D), intent(in) :: this
    !< incompressible SDC Method

    integer, intent(in) :: l
    !< level index

    real(RNP), intent(in) :: t
    !< start time

    real(RNP), intent(in) :: dt
    !< full time-step size

    type(BoundaryVariable_3D), intent(in) :: bv_sdc(:,0:)
    !< spacetime boundary values

    class(SpacetimeVariable_3D), intent(in) :: mu_sdc
    !< μ, kinematic bulk viscosity

    class(SpacetimeVariable_3D), intent(in) :: nu_sdc
    !< ν, kinematic shear viscosity

    class(SpacetimeVariable_3D), intent(in) :: u_sdc
    !< u = [v, p], velocity and pressure

    class(MeshVariable_3D), intent(in) :: u0
    !< initial values

    class(SpacetimeVariable_3D), intent(inout) :: r_sdc
    !< result

    ! internal variables .......................................................

    real(RNP), allocatable, save :: mm(:,:,:,:)
    real(RNP), allocatable, save :: up(:,:,:,:,:)
    real(RNP), allocatable, save :: pp(:,:,:,:)
    real(RNP), allocatable, save :: f_c(:,:,:,:,:)
    real(RNP), allocatable, save :: f_d(:,:,:,:,:)
    real(RNP), allocatable, save :: f_s(:,:,:,:,:)
    real(RNP), allocatable, save :: grad_p(:,:,:,:,:)
    real(RNP), allocatable, save :: t_col(:)

    integer :: na, ne, np, po_t
    integer :: c, e, m, i

    ! initialization ...........................................................

    np   = this % ins_op(l) % eop_u % po + 1
    po_t = this % ml_op_u % po_t(l)
    ne   = this % ml_op_u % sem(l) % mesh % n_elem
    na   = this % ml_op_u % sem(l) % mesh % n_elem_active

    !$omp master
    allocate(mm(np,np,np,ne))
    allocate(up(np,np,6,ne,6),source=ZERO)
    allocate(f_c(np,np,np,ne,3),source=ZERO)
    allocate(f_d(np,np,np,ne,3),source=ZERO)
    allocate(f_s(np,np,np,ne,3),source=ZERO)
    allocate(pp(np,np,6,ne),source=ZERO)
    allocate(grad_p(np,np,np,ne,3),source=ZERO)
    allocate(t_col(0:po_t))
    !$omp end master
    !$omp barrier

    call this % ins_op(l) % sem_u % Get_DG_DiagonalMassMatrix(mm)

    t_col = this % ml_op_u % sdc(l) % CollocationPoints(t,dt)

    ! initialize residual ......................................................

    do m = 0, po_t
      r_sdc % var(m,1) % val = ZERO
    end do

    associate( w_nn_col => this % ml_op_u % sdc(l) % w_nn_col &
             , mesh     => this % ml_op_u % sem(l) % mesh     &
             , sem_u    => this % ins_op(l) % sem_u           &
             , eop_u    => this % ins_op(l) % eop_u           &
             , vp       => up(:,:,:,:,1:3)                    &
             , sp       => up(:,:,:,:,4:6)                    )

      ! temporal contribution ..................................................

      ! RR: first collocation node uses u0 as predecessor
      if (this % ml_op_u % sdc(l) % nodes /= 'L') then

        associate( u_m => u_sdc % var(0,1) % val &
                 , r_m => r_sdc % var(0,1) % val )

          call GetOuterVectorTraces_3D(mesh,u_m(:,:,:,:,1:3),vp)

          call TPO_Div( eop_u                        &
                      , sem_u                        &
                      , u_m(:,:,:,:,1:3)            &
                      , vp                          &
                      , r_m(:,:,:,:,4) )

          do e = 1, na
            do c = 1, 3
              r_m(:,:,:,e,c) = mm(:,:,:,e) &
                               * (u_m(:,:,:,e,c)-u0%val(:,:,:,e,c))
            end do

            r_m(:,:,:,e,4) = mm(:,:,:,e) * r_m(:,:,:,e,4)
          end do

        end associate

      end if

      ! all remaining nodes
      do m = 1, po_t

        associate( u_m  => u_sdc % var(m  ,1) % val &
                 , u_mm => u_sdc % var(m-1,1) % val &
                 , r_m  => r_sdc % var(m  ,1) % val )

          call GetOuterVectorTraces_3D(mesh,u_m(:,:,:,:,1:3),vp)

          call TPO_Div( eop_u                        &
                      , sem_u                        &
                      , u_m(:,:,:,:,1:3)            &
                      , vp                          &
                      , r_m(:,:,:,:,4) )

          do e = 1, na
            do c = 1, 3
              r_m(:,:,:,e,c) = mm(:,:,:,e) &
                               * (u_m(:,:,:,e,c)-u_mm(:,:,:,e,c))
            end do

            r_m(:,:,:,e,4) = mm(:,:,:,e) * r_m(:,:,:,e,4)
          end do

        end associate

      end do

      ! high-order quadrature contribution ....................................

      do i = 0, po_t

        associate( u_i  => u_sdc  % var(i,1) % val            &
                 , mu_i => mu_sdc % var(i,1) % val(:,:,:,:,1) &
                 , nu_i => nu_sdc % var(i,1) % val(:,:,:,:,1) &
                 , bv_i => bv_sdc(:,i)                        )

          if (this % problem % stokes) then
            call SetArray(f_c,ZERO,multi=.true.)
          else
            call GetOuterVectorTraces_3D(mesh,u_i(:,:,:,:,1:3),vp)
            call this % ins_op(l) % GetConvectionTerm &
              (u_i(:,:,:,:,1:3),vp,f_c)
          end if

          call this % ins_op(l) % GetDiffusionTerm &
            ( mu_i                                &
            , nu_i                                &
            , u_i(:,:,:,:,1:3)                    &
            , vp,sp,f_d                           &
            , bv_i                                &
            , xout=.true.                         &
            , form=0 )

          call this % problem % GetExternalSources &
            ( sem_u % metrics % x                  &
            , t_col(i)                             &
            , f_s )

          call GetOuterTraces_3D(mesh,u_i(:,:,:,:,4),pp)

          call TPO_Grad( eop_u                  &
                       , sem_u                  &
                       , u_i(:,:,:,:,4)         &
                       , pp                     &
                       , grad_p )

          ! RR: update residual at m=0
          if (this % ml_op_u % sdc(l) % nodes /= 'L') then

            do e = 1, na
              do c = 1, 3
                r_sdc % var(0,1) % val(:,:,:,e,c) = &
                  r_sdc % var(0,1) % val(:,:,:,e,c) &
                  - dt * w_nn_col(0,i)              &
                  * ( f_c(:,:,:,e,c)               &
                    + f_d(:,:,:,e,c)               &
                    - mm(:,:,:,e) * grad_p(:,:,:,e,c) &
                    + mm(:,:,:,e) * f_s(:,:,:,e,c) )
              end do
            end do

          end if

          ! all remaining nodes
          do m = 1, po_t

            do e = 1, na
              do c = 1, 3
                r_sdc % var(m,1) % val(:,:,:,e,c) = &
                  r_sdc % var(m,1) % val(:,:,:,e,c) &
                  - dt * w_nn_col(m,i)              &
                  * ( f_c(:,:,:,e,c)               &
                    + f_d(:,:,:,e,c)               &
                    - mm(:,:,:,e) * grad_p(:,:,:,e,c) &
                    + mm(:,:,:,e) * f_s(:,:,:,e,c) )
              end do
            end do

          end do

        end associate

      end do

      ! zero inactive elements ................................................

      if (this % ml_op_u % sdc(l) % nodes /= 'L') then
        do c = 1, 4
          do e = na+1, ne
            r_sdc % var(0,1) % val(:,:,:,e,c) = ZERO
          end do
        end do
      end if

      do m = 1, po_t
        do c = 1, 4
          do e = na+1, ne
            r_sdc % var(m,1) % val(:,:,:,e,c) = ZERO
          end do
        end do
      end do

    end associate

    !$omp master
    deallocate(mm,up,f_c,f_d,f_s,pp,grad_p,t_col)
    !$omp end master

  end subroutine SDC_ApplyOperator

  !=============================================================================

end submodule MP_ApplyOperator
