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

!> summary:  Implementation of the INS SDC Euler Corrector
!> author:   Erik Pfister
!> date:     2026/04/22
!===============================================================================

submodule (ML__INS__SDC__3D) MP_Corrector
 
  use Kind_Parameters
  use Constants
  use Array_Assignments
  use XMPI

  use TPO__Div__3D
  use TPO__Grad__3D
  use Trace_Operators__3D
  use Element_Face_Transfer_Buffer__3D
  use Boundary_Variable__3D
 
  use Logging_Levels
  implicit none

contains

  !-----------------------------------------------------------------------------
  !> INS SDC Corrector
  !>
  !> Assumes that there is an initialized u from e.g. a Predictor
  !> TBD
  !> TBD

  module subroutine SDC_Corrector( this, l, t, dt, bv_x_sdc, bv_u_sdc, u_sdc   &
                                 , u0, f_s_sdc, n_sweep, mu_sdc, nu_sdc, g_sdc )

    ! arguments ................................................................

    class(ML_INS_SDC_Method_3D), intent(in) :: this
    !< incompressible SDC Method

    integer, intent(in) :: l
    !< level index

    real(RNP), intent(in) :: t
    !< start time

    real(RNP), intent(in) :: dt
    !< full time-step size

    type(BoundaryVariable_3D), intent(in) :: bv_x_sdc(:,0:)
    type(BoundaryVariable_3D), intent(in) :: bv_u_sdc(:,0:)
    !< boundary values

    class(SpacetimeVariable_3D), intent(inout) :: u_sdc
    !< u(x,t)

    class(MeshVariable_3D), intent(in) :: u0
    !< u(x,t0)

    class(SpacetimeVariable_3D), intent(in) :: f_s_sdc
    !< source term / RHS

    integer, intent(in) :: n_sweep
    !< number of correction sweep

    class(SpacetimeVariable_3D), intent(inout) :: mu_sdc
    !< μ, kinematic bulk viscosity
    class(SpacetimeVariable_3D), intent(inout) :: nu_sdc
    !< ν, kinematic shear viscosity

    class(SpacetimeVariable_3D), optional, intent(in) :: g_sdc
    !< FAS RHS

    ! Internal variables .......................................................

    real(RNP), allocatable, save :: inv_mm(:,:,:,:)

    ! Quantities at the fixed left boundary u0
    real(RNP), allocatable, save :: f_c_0(:,:,:,:,:)
    real(RNP), allocatable, save :: h_d_0(:,:,:,:,:)
    real(RNP), allocatable, save :: h_c_0(:,:,:,:,:)
    real(RNP), allocatable, save :: h_p_0(:,:,:,:,:)
    real(RNP), allocatable, save :: f_ho_0(:,:,:,:,:)
    real(RNP), allocatable, save :: f_s_0(:,:,:,:,:)
    real(RNP), allocatable, save :: mu_0(:,:,:,:)
    real(RNP), allocatable, save :: nu_0(:,:,:,:)
    type(BoundaryVariable_3D), allocatable, save :: bv_u_0(:)

    ! Quantities at collocation nodes m = 0:po_t
    real(RNP), allocatable, save :: f_c_sdc(:,:,:,:,:,:)
    real(RNP), allocatable, save :: h_d_sdc(:,:,:,:,:,:)
    real(RNP), allocatable, save :: h_c_sdc(:,:,:,:,:,:)
    real(RNP), allocatable, save :: h_p_sdc(:,:,:,:,:,:)
    real(RNP), allocatable, save :: f_ho_sdc(:,:,:,:,:,:)
    real(RNP), allocatable, save :: f_stokes(:,:,:,:,:,:)

    real(RNP), allocatable, save :: s(:,:,:,:,:)
    real(RNP), allocatable, save :: h(:,:,:,:,:)

    real(RNP), allocatable :: t_col(:)
    real(RNP), allocatable :: dt_col(:)

    ! Control ..................................................................

    logical :: first

    ! Auxiliary ................................................................

    integer :: m, np, po, po_t, i, n, e, c, b

    associate( sdc      => this % ml_op_u % sdc(l)            &
             , sem      => this % ml_op_u % sem(l)            &
             , w_nn_col => this % ml_op_u % sdc(l) % w_nn_col &
             , mesh     => this % ml_op_u % sem(l) % mesh     )

      po   = this % ins_op(l) % eop_u % po
      np   = po + 1
      po_t = this % ml_op_u % po_t(l)

      allocate(t_col(0:po_t))
      allocate(dt_col(0:po_t))

      t_col(0:po_t) = sdc % CollocationPoints(t, dt)

      dt_col(0) = t_col(0) - t

      do m = 1, po_t
        dt_col(m) = t_col(m) - t_col(m-1)
      end do

      ! Reallocate work arrays if their dimensions have changed ................

      if (allocated(f_c_sdc)) then

        if (    size(f_c_sdc,1) /= np            &
           .or. size(f_c_sdc,2) /= np            &
           .or. size(f_c_sdc,3) /= np            &
           .or. size(f_c_sdc,4) /= mesh % n_elem &
           .or. size(f_c_sdc,6) /= po_t + 1 ) then

          deallocate(inv_mm)
          deallocate(f_c_0,h_d_0,h_c_0,h_p_0,f_ho_0)
          deallocate(f_s_0,mu_0,nu_0,bv_u_0)
          deallocate(f_c_sdc,h_d_sdc,h_c_sdc,h_p_sdc)
          deallocate(f_ho_sdc,f_stokes,s,h)

        end if

      end if

      if (allocated(f_c_sdc)) then

        first = .false.

      else

        first = .true.

        allocate(inv_mm(np,np,np,mesh%n_elem),source=ZERO)

        allocate(s(np,np,np,mesh%n_elem,3),source=ZERO)
        allocate(h(np,np,np,mesh%n_elem,3),source=ZERO)

        ! Fixed left-boundary quantities
        allocate(f_c_0(np,np,np,mesh%n_elem,3),source=ZERO)
        allocate(h_d_0(np,np,np,mesh%n_elem,3),source=ZERO)
        allocate(h_c_0(np,np,np,mesh%n_elem,3),source=ZERO)
        allocate(h_p_0(np,np,np,mesh%n_elem,3),source=ZERO)
        allocate(f_ho_0(np,np,np,mesh%n_elem,3),source=ZERO)
        allocate(f_s_0(np,np,np,mesh%n_elem,3),source=ZERO)
        allocate(mu_0(np,np,np,mesh%n_elem),source=ZERO)
        allocate(nu_0(np,np,np,mesh%n_elem),source=ZERO)

        ! Collocation-node quantities
        allocate(f_c_sdc(np,np,np,mesh%n_elem,3,0:po_t),source=ZERO)
        allocate(h_d_sdc(np,np,np,mesh%n_elem,3,0:po_t),source=ZERO)
        allocate(h_c_sdc(np,np,np,mesh%n_elem,3,0:po_t),source=ZERO)
        allocate(h_p_sdc(np,np,np,mesh%n_elem,3,0:po_t),source=ZERO)
        allocate(f_ho_sdc(np,np,np,mesh%n_elem,3,0:po_t),source=ZERO)
        allocate(f_stokes(np,np,np,mesh%n_elem,4,0:po_t),source=ZERO)

        allocate(bv_u_0(mesh % n_bound))
        do b = 1, mesh % n_bound
          call bv_u_0(b) % Init(mesh % boundary(b),po,nc=4)
        end do

      end if

      ! Inverse diagonal mass matrix
      call sem % Get_DG_DiagonalMassMatrix(inv_mm)
      inv_mm = ONE / inv_mm

      ! Collocation substep sizes
      dt_col(0) = t_col(0) - t

      do m = 1, po_t
        dt_col(m) = t_col(m) - t_col(m-1)
      end do


      !########################################################################
      ! Auxiliary quantities at the fixed left boundary u0

      ! Quantities at the fixed left boundary t = t0 ..........................

      call this % problem % GetExternalSources( &
        this % ml_op_u % sem(l) % metrics % x, t, f_s_0(:,:,:,:,1:3))
      if (this % ins_op(l) % HasVariableViscosity()) then
        call this % ins_op(l) % GetVariableViscosity( &
          t, u0 % val, mu_0, nu_0)
      else
        mu_0 = this % ins_op(l) % mu_0
        nu_0 = this % ins_op(l) % nu_0
      end if

      do b = 1, mesh % n_bound
        select case (this % problem % bc_v(b))
        case ('D')
          !?????????? bv_x_sdc konstant in time?! ???????????
          call this % problem % GetBoundaryValues( &
            b, bv_x_sdc(b,0) % val, t, bv_u_0(b) % val)
        case default
          bv_u_0(b) % val = ZERO
        end select
      end do

      associate( u_0 => u0 % val )

        call PrepStep( this , l    = l       &
                            , m    = 0       &
                            , mu   = mu_0    &
                            , nu   = nu_0    &
                            , bv_u = bv_u_0  &
                            , u    = u_0     &
                            , f_c  = f_c_0   )

      end associate

      !########################################################################
      ! Correction sweeps .....................................................

      Sweeps: do n = 1, n_sweep

        h_c_sdc  = ZERO
        h_d_sdc  = ZERO
        h_p_sdc  = ZERO
        f_ho_sdc = ZERO

        ! Old-sweep quantities at the fixed left boundary
        associate( u_0 => u0 % val )

          if (this % ins_op(l) % HasVariableViscosity()) then
            call this % ins_op(l) % GetVariableViscosity &
              (t, u_0, mu_0, nu_0)
          end if

          call PrepSweep( this , l    = l        &
                               , m    = 0        &
                               , mu   = mu_0     &
                               , nu   = nu_0     &
                               , bv_u = bv_u_0   &
                               , u    = u_0      &
                               , h_d  = h_d_0    &
                               , h_p  = h_p_0    &
                               , h_c  = h_c_0    &
                               , f_ho = f_ho_0   )

        end associate

        ! Old-sweep quantities at all collocation nodes
        do m = 0, po_t

          associate( u_m  => u_sdc  % var(m,1) % val            &
                   , mu_m => mu_sdc % var(m,1) % val(:,:,:,:,1) &
                   , nu_m => nu_sdc % var(m,1) % val(:,:,:,:,1) )

            if (this % ins_op(l) % HasVariableViscosity()) then
              call this % ins_op(l) % GetVariableViscosity &
                (t_col(m), u_m, mu_m, nu_m)
            end if


            call PrepSweep( this , l    = l                     &
                                 , m    = m                     &
                                 , mu   = mu_m                  &
                                 , nu   = nu_m                  &
                                 , bv_u = bv_u_sdc(:,m)         &
                                 , u    = u_m                   &
                                 , h_d  = h_d_sdc (:,:,:,:,:,m) &
                                 , h_p  = h_p_sdc (:,:,:,:,:,m) &
                                 , h_c  = h_c_sdc (:,:,:,:,:,m) &
                                 , f_ho = f_ho_sdc(:,:,:,:,:,m) )

          end associate

        end do

        !######################################################################
        ! First Radau-right collocation node
        !
        ! The predecessor of u_sdc(0) is the fixed left-boundary state u0.
        if (sdc % nodes == 'RR') then

          m = 0

          s = ZERO
          h = ZERO

          ! High-order quadrature contribution over all collocation nodes
          do i = 0, po_t

            associate( f_s_i =>                              &
              f_s_sdc % var(i,1) % val(:,:,:,:,1:3) )

              s(:,:,:,:,:) = s(:,:,:,:,:)                    &
                           + dt * w_nn_col(m,i)               &
                           * ( f_ho_sdc(:,:,:,:,:,i)          &
                             + f_s_i )

            end associate

          end do

          if (present(g_sdc)) then

            associate( g_m => g_sdc % var(m,1) % val )

              do e = 1, mesh % n_elem_active
                do c = 1, 3
                  s(:,:,:,e,c) = s(:,:,:,e,c)                &
                               + inv_mm(:,:,:,e)              &
                               * g_m(:,:,:,e,c)
                end do
              end do

            end associate

          end if

          h(:,:,:,:,:) = dt_col(m)                           &
                       * ( h_c_0                              &
                         + h_d_sdc(:,:,:,:,:,m)               &
                         + h_p_sdc(:,:,:,:,:,m) )

          associate( u_left => u0 % val(:,:,:,:,1:3) )

            f_stokes(:,:,:,:,1:3,m) = ONE / dt_col(m)        &
                                    * ( u_left                &
                                      + s                     &
                                      - h )                   &
                                    + f_c_0(:,:,:,:,1:3)

          end associate

          if (present(g_sdc)) then

            associate( g_m => g_sdc % var(m,1) % val )

              do e = 1, mesh % n_elem_active
                f_stokes(:,:,:,e,4,m) = inv_mm(:,:,:,e)      &
                                      * g_m(:,:,:,e,4)
              end do

            end associate

          end if

          associate( u_m  => u_sdc  % var(m,1) % val            &
                   , mu_m => mu_sdc % var(m,1) % val(:,:,:,:,1) &
                   , nu_m => nu_sdc % var(m,1) % val(:,:,:,:,1) )

            call this % ins_op(l) % StokesSolver &
              ( dt_col(m)                      &
              , f_stokes(:,:,:,:,:,m)          &
              , bv_u_sdc(:,m)                  &
              , mu_m                           &
              , nu_m                           &
              , u_m )

            call PrepStep( this , l    = l                     &
                                , m    = m                     &
                                , mu   = mu_m                  &
                                , nu   = nu_m                  &
                                , bv_u = bv_u_sdc(:,m)         &
                                , u    = u_m                   &
                                , f_c  = f_c_sdc(:,:,:,:,:,m) )

          end associate

        end if

        !######################################################################
        ! Initialize f_c_0 GLL

        if (sdc % nodes == 'L') then
          associate( u_m  => u_sdc  % var(0,1) % val            &
                   , mu_m => mu_sdc % var(0,1) % val(:,:,:,:,1) &
                   , nu_m => nu_sdc % var(0,1) % val(:,:,:,:,1) )

            call PrepStep( this , l    = l                     &
                                , m    = 0                     &
                                , mu   = mu_m                  &
                                , nu   = nu_m                  &
                                , bv_u = bv_u_sdc(:,0)         &
                                , u    = u_m                   &
                                , f_c  = f_c_sdc(:,:,:,:,:,0) )

          end associate
        end if

        !######################################################################
        ! Remaining collocation nodes
        !
        ! GLL: corrects m = 1,...,po_t
        ! RR:  corrects m = 1,...,po_t after the separate m = 0 step
        do m = 1, po_t

          s = ZERO
          h = ZERO

          ! High-order quadrature contribution over all collocation nodes
          do i = 0, po_t

            associate( f_s_i =>                              &
              f_s_sdc % var(i,1) % val(:,:,:,:,1:3) )

              s(:,:,:,:,:) = s(:,:,:,:,:)                    &
                           + dt * w_nn_col(m,i)               &
                           * ( f_ho_sdc(:,:,:,:,:,i)          &
                             + f_s_i )

            end associate

          end do

          if (present(g_sdc)) then

            associate( g_m => g_sdc % var(m,1) % val )

              do e = 1, mesh % n_elem_active
                do c = 1, 3
                  s(:,:,:,e,c) = s(:,:,:,e,c)                &
                               + inv_mm(:,:,:,e)              &
                               * g_m(:,:,:,e,c)
                end do
              end do

            end associate

          end if

          h(:,:,:,:,:) = dt_col(m)                           &
                       * ( h_c_sdc(:,:,:,:,:,m-1)            &
                         + h_d_sdc(:,:,:,:,:,m)              &
                         + h_p_sdc(:,:,:,:,:,m) )

          associate( u_mm =>                                 &
            u_sdc % var(m-1,1) % val(:,:,:,:,1:3) )

            f_stokes(:,:,:,:,1:3,m) = ONE / dt_col(m)        &
                                    * ( u_mm                  &
                                      + s                     &
                                      - h )                   &
                                    + f_c_sdc(:,:,:,:,1:3,m-1)

          end associate

          if (present(g_sdc)) then

            associate( g_m => g_sdc % var(m,1) % val )

              do e = 1, mesh % n_elem_active
                f_stokes(:,:,:,e,4,m) = inv_mm(:,:,:,e)      &
                                      * g_m(:,:,:,e,4)
              end do

            end associate

          end if

          associate( u_m  => u_sdc  % var(m,1) % val            &
                   , mu_m => mu_sdc % var(m,1) % val(:,:,:,:,1) &
                   , nu_m => nu_sdc % var(m,1) % val(:,:,:,:,1) )

            call this % ins_op(l) % StokesSolver &
              ( dt_col(m)                      &
              , f_stokes(:,:,:,:,:,m)          &
              , bv_u_sdc(:,m)                  &
              , mu_m                           &
              , nu_m                           &
              , u_m )

            call PrepStep( this , l    = l                     &
                                , m    = m                     &
                                , mu   = mu_m                  &
                                , nu   = nu_m                  &
                                , bv_u = bv_u_sdc(:,m)         &
                                , u    = u_m                   &
                                , f_c  = f_c_sdc(:,:,:,:,:,m) )

          end associate

        end do

      end do Sweeps

      !!!!omp master 
      deallocate(f_c_0,h_d_0,h_c_0,h_p_0,f_ho_0)
      deallocate(f_s_0,mu_0,nu_0,bv_u_0)
      deallocate(h_p_sdc,f_c_sdc,h_d_sdc,t_col,dt_col)
      deallocate(s,h,f_ho_sdc,f_stokes,h_c_sdc,inv_mm)

    end associate

  end subroutine SDC_Corrector

  !-----------------------------------------------------------------------------
  !> Preperations before sub-time step
  ! f_stokes_{m}^{k} = f(f_c_{m-1}^{k}, v_{m-1}^{k}) 
  ! f_c_{m-1}^{k} = f(v_{m-1}^{k})
  subroutine PrepStep( this, l, m, mu   &
                     , nu, bv_u, u, f_c )
    class(ML_INS_SDC_Method_3D), intent(in)  :: this
    integer,                     intent(in)  :: l           !< level index
    integer,                     intent(in)  :: m           !< sub-time point
    real(RNP), contiguous,       intent(in)  :: mu(:,:,:,:) !<variable bulk diffusivity μ
    real(RNP), contiguous,       intent(in)  :: nu(:,:,:,:) !<variable shear diffusivity v
    type(BoundaryVariable_3D),   intent(in)  :: bv_u(:)
    real(RNP), contiguous,       intent(in)  :: u   (:,:,:,:,:)  ! 
    real(RNP), contiguous,       intent(out) :: f_c (:,:,:,:,:)  ! convection term

    ! internal variables .......................................................

    real(RNP), allocatable, save :: inv_mm(:,:,:,:) ! inverse diagonal mass matrix
    real(RNP), allocatable, save :: vp (:,:,:,:,:)  ! outer velocity traces v⁺
    real(RNP), allocatable, save :: sp (:,:,:,:,:)  ! outer viscous flux traces s⁺

    ! auxiliary
    integer :: e, d, np
    class(SDC_Method), allocatable :: sdc

    associate( mesh    => this % ml_op_u % sem(l) %  mesh &
             , sem_u   => this % ins_op(l) % sem_u        &
             , eop_u   => this % ins_op(l) % eop_u        &
             , problem => this % problem                  &
             , v       => u(:,:,:,:,1:3)                  )

       np = eop_u % po + 1

       allocate( inv_mm (np, np, np, mesh % n_elem   ), source = ZERO )
       allocate( vp     (np, np,  6, mesh % n_elem, 3), source = ZERO )
       allocate( sp     (np, np,  6, mesh % n_elem, 3), source = ZERO )

       ! inverse diagonal mass matrix
       call sem_u % Get_DG_DiagonalMassMatrix(inv_mm)
       inv_mm = 1 / inv_mm

       ! RHS ....................................................................

       ! convection term
       if (problem % stokes) then
         call SetArray(f_c, ZERO, multi = .true.)
       else
         call GetOuterVectorTraces_3D(mesh, v, vp)
         call this % ins_op(l) % GetConvectionTerm(v, vp, f_c)
       end if

       do e = 1, mesh % n_elem
         do d = 1, 3
           f_c(:,:,:,e,d) = inv_mm(:,:,:,e) * f_c(:,:,:,e,d)
         end do
       end do

       deallocate(sp,vp,inv_mm)

     end associate

  end subroutine PrepStep

  !-----------------------------------------------------------------------------
  !> Preperations before sweep

  subroutine PrepSweep( this, l, m, mu, nu, bv_u &
                      , u, h_d, h_p, h_c, f_ho   )
    class(ML_INS_SDC_Method_3D), intent(in)  :: this
    integer,                     intent(in)  :: l               !< level index
    integer,                     intent(in)  :: m               !< sub-time point
    real(RNP), contiguous,       intent(in)  :: mu(:,:,:,:)     !< variable bulk diffusivity μ
    real(RNP), contiguous,       intent(in)  :: nu(:,:,:,:)     !< variable shear diffusivity v
    type(BoundaryVariable_3D),   intent(in)  :: bv_u(:)         !
    real(RNP), contiguous,       intent(in)  :: u  (:,:,:,:,:)  ! 
    real(RNP), contiguous,       intent(out) :: h_d (:,:,:,:,:) !  viscous diffusion term
    real(RNP), contiguous,       intent(out) :: h_p (:,:,:,:,:) !  negative pressure gradient
    real(RNP), contiguous,       intent(out) :: h_c (:,:,:,:,:)
    real(RNP), contiguous,       intent(out) :: f_ho(:,:,:,:,:) !  high order RHS

    ! internal variables .......................................................

    real(RNP), allocatable, save :: inv_mm(:,:,:,:)   ! inverse diagonal mass matrix
    real(RNP), allocatable, save :: vp    (:,:,:,:,:) ! outer velocity traces v⁺
    real(RNP), allocatable, save :: sp    (:,:,:,:,:) ! outer viscous flux traces s⁺
    real(RNP), allocatable, save :: pp    (:,:,:,:)   ! outer pressure traces p⁺

    ! auxiliary
    integer :: e, d, np
    logical :: calc_p
    class(SDC_Method), allocatable :: sdc

    associate( v       => u(:,:,:,:,1:3)                  &
             , p       => u(:,:,:,:,4  )                  &
             , mesh    => this % ml_op_u % sem(l) % mesh  &
             , sem_u   => this % ins_op(l) % sem_u        & !!sem_u aus ml_op_u oder ins_op?!
             , eop_u   => this % ins_op(l) % eop_u        &
             , problem => this % problem                  )

       np = eop_u % po + 1

       allocate( inv_mm (np, np, np, mesh % n_elem   ), source = ZERO )
       allocate( vp     (np, np,  6, mesh % n_elem, 3), source = ZERO )
       allocate( sp     (np, np,  6, mesh % n_elem, 3), source = ZERO )
       allocate( pp     (np, np,  6, mesh % n_elem)   , source = ZERO )

       ! inverse diagonal mass matrix
       call sem_u % Get_DG_DiagonalMassMatrix(inv_mm)
       inv_mm = 1 / inv_mm

       ! RHS ....................................................................

       ! diffusion term f_ho_m = f_d_m
       call this % ins_op(l) % GetDiffusionTerm( mu, nu, v, vp, sp, f_ho, bv_u  &
                                               , xout = .true., form = 0        )

       ! diffusion term f_d_m for h
       call this % ins_op(l) % GetDiffusionTerm( mu, nu, v, vp, sp, h_d, bv_u  &
                                               , xout = .true., form = 0       )

       ! convection term f_ho_m = f_d_m + f_c_m
       if (problem % stokes) then
          call SetArray(h_c, ZERO, multi = .true.)
       else
          call GetOuterVectorTraces_3D(mesh, v, vp)
          call this % ins_op(l) % GetConvectionTerm(v, vp, h_c)
       end if
       f_ho = f_ho + h_c

       calc_p = .true.
       ! pressure term
       if(calc_p) then
         ! compute f_p_m = - grad_p_m
         call GetOuterTraces_3D(mesh, p, pp)
         call TPO_Grad(this % ins_op(l) % eop_u, this % ins_op(l) % sem_u, p, pp, h_p)
         h_p = - h_p
       else
         h_p = 0.
       end if

       do e = 1, mesh % n_elem
         do d = 1, 3
           f_ho(:,:,:,e,d) = inv_mm(:,:,:,e) * f_ho(:,:,:,e,d)
           h_d (:,:,:,e,d) = inv_mm(:,:,:,e) * h_d (:,:,:,e,d)
           h_c (:,:,:,e,d) = inv_mm(:,:,:,e) * h_c (:,:,:,e,d)
         end do
       end do

       ! f_ho = f_d_m + f_c_m - grad_p_m
       f_ho = f_ho + h_p

       deallocate(sp,vp,pp,inv_mm)

    end associate

  end subroutine PrepSweep

  !=============================================================================

end submodule MP_Corrector
