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

!> summary:  V-cycle for INS MLSDC
!> author:   Erik Pfister
!> date:     2026/04/22
!===============================================================================

submodule (ML__INS__SDC__3D) MP_MG_V_Cycle
  use FC__Spacetime_Projection__3D
  use FC__Spacetime_Restriction__3D
  use CF__Spacetime_Interpolation__3D
  use Constants
  use INS__Flow_Characteristics__3D

  implicit none

contains

  !-----------------------------------------------------------------------------
  !> Print the velocity-divergence norm at every temporal node of one level.

  subroutine PrintTransferDivergence(this, u, l, cycle, t, dt, stage)
    class(ML_INS_SDC_Method_3D), intent(in) :: this
    class(SpacetimeVariable_3D), intent(in) :: u
    integer, intent(in) :: l, cycle
    real(RNP), intent(in) :: t, dt
    character(len=*), intent(in) :: stage

    type(INS_FlowCharacteristics_3D), save :: flow_char
    real(RNP), allocatable :: t_col(:)
    integer :: i

    if (.not. this % transfer_divergence_diagnostics) return

    allocate(t_col(0:u % po_t))
    t_col = this % ml_op_u % sdc(l) % CollocationPoints(t, dt)

    do i = 0, u % po_t
      call flow_char % Evaluate( ins_op = this % ins_op(l)    &
                               , t      = t_col(i)            &
                               , u      = u % var(i,1) % val )
      if (this % ins_op(l) % mesh % part == 0) then
        !$omp master
        write(*,'(A,1X,A,1X,I0,1X,A,I0,1X,A,I0,1X,A,ES24.16)') &
          '#TRANSFER_DIV#', trim(stage), cycle, 'level=', l, 'node=', i, &
          'div_v=', flow_char % div_v
        !$omp end master
      end if
    end do

    deallocate(t_col)

  end subroutine PrintTransferDivergence

  module subroutine MG_V_Cycle( this, t, dt, mu_sdc, nu_sdc, bv_x_sdc, bv_u_sdc &
                              , f_s_sdc, u0, u_sdc, n_cyc, n_coarse, n_pre     &
                              , l_top, post_smooth                              )

    class(ML_INS_SDC_Method_3D), intent(in) :: this

    real(RNP), intent(in) :: t
    !< start time

    real(RNP), intent(in) :: dt
    !< full time-step size

    class(ML_SpacetimeVariable_3D), intent(inout) :: mu_sdc
    !< spacetime bulk viscosity

    class(ML_SpacetimeVariable_3D), intent(inout) :: nu_sdc
    !< spacetime shear viscosity

    class(ML_SpacetimeBoundaryVariable_3D), intent(in) :: bv_x_sdc
    !< spacetime x boundary values

    class(ML_SpacetimeBoundaryVariable_3D), intent(in) :: bv_u_sdc
    !< spacetime u boundary values

    class(ML_SpacetimeVariable_3D), intent(in) :: f_s_sdc
    !< spacetime source RHS

    class(ML_MeshVariable_3D), intent(in) :: u0
    !< spacetime initial values

    class(ML_SpacetimeVariable_3D), intent(inout) :: u_sdc
    !< spacetime nodal solution vector

    integer, optional, intent(in) :: n_cyc
    !< number of V-cycles

    integer, optional, intent(in) :: n_coarse
    !< number of coarse sweeps

    integer, optional, intent(in) :: n_pre
    !< number of pre-smoothing sweeps

    integer, optional, intent(in) :: l_top
    !< finest active level

    logical, optional, intent(in) :: post_smooth
    !< perform the finest-level post-sweep in the final V-cycle

    ! internal variables :::::::::::::::::::::::::::::::::::::::::::::::::::::::

    type(ML_SpacetimeVariable_3D), allocatable, save :: g_sdc, r, w, z

    integer :: l_top_, n_cyc_, n_coarse_, n_pre_
    integer :: c, e, l, m, i
    logical :: post_smooth_

    associate( problem  => this % problem       &
             , sem      => this % ml_op_u % sem &
             , sdc      => this % ml_op_u % sdc )

      ! initialization :::::::::::::::::::::::::::::::::::::::::::::::::::::::::

      if (present(n_cyc)) then
        n_cyc_ = n_cyc
      else
        n_cyc_ = 1
      end if

      if (present(n_coarse)) then
        n_coarse_ = n_coarse
      else
        n_coarse_ = 2
      end if

      if (present(n_pre)) then
        n_pre_ = n_pre
      else
        n_pre_ = 1
      end if

      if (present(l_top)) then
        l_top_ = min(l_top, size(sem))
      else
        l_top_ = size(sem)
      end if

      if (present(post_smooth)) then
        post_smooth_ = post_smooth
      else
        post_smooth_ = .true.
      end if

      !$omp master !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      allocate(r, w, z, g_sdc)
      call g_sdc  % Init(this%ml_op_u, nc = problem%nc)
      call r      % Init(this%ml_op_u, nc = problem%nc)
      call w      % Init(this%ml_op_u, nc = problem%nc)
      call z      % Init(this%ml_op_u, nc = 1         )
      !$omp end master !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      ! V cycles :::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::
      V_OUTER: do m = 1, n_cyc_

        ! The finest active level has no FAS correction.
        do i = 0, this % ml_op_u % po_t(l_top_)
          g_sdc % level(l_top_) % var(i,1) % val = ZERO
        end do

        ! DOWN :::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

        V_DOWN: do l = l_top_, 2, -1

          associate( mesh_l => this % ml_op_u % sem(l  ) % mesh &
                   , mesh_p => this % ml_op_u % sem(l-1) % mesh &
                   , u_l    => u_sdc    % level(l  )            &
                   , u_p    => u_sdc    % level(l-1)            &
                   , g_l    => g_sdc    % level(l  )            &
                   , g_p    => g_sdc    % level(l-1)            &
                   , r_l    => r        % level(l  )            &
                   , r_p    => r        % level(l-1)            &
                   , w_p    => w        % level(l-1)            &
                   , bv_u_l => bv_u_sdc % level(l  ) % var      &
                   , bv_x_l => bv_x_sdc % level(l  ) % var      )

            if (log_level_multigrid_cycle > 0) then
              !$omp master
              if (mesh_l % part == 0) then
                write(*,'(99(G0,X))') 'MLSDC V cycle',m, 'down l =',l
              end if
              !$omp end master
            end if

            ! pre-smoothing and residual computation ..........................

            if ((l /= l_top_) .or. (l == l_top_ .and. m == 1)) then

              call this % SDC_Corrector( l        = l                  &
                                       , t        = t                  &
                                       , dt       = dt                 &
                                       , bv_x_sdc = bv_x_l             &
                                       , bv_u_sdc = bv_u_l             &
                                       , u_sdc    = u_l                &
                                       , u0       = u0 % level(l)      &
                                       , f_s_sdc  = f_s_sdc % level(l) &
                                       , n_sweep  = n_pre_             &
                                       , mu_sdc   = mu_sdc  % level(l) &
                                       , nu_sdc   = nu_sdc  % level(l) &
                                       , g_sdc    = g_l                )

            end if

            ! residual
            ! r_l = g_l - F_l(u_l)
            if (this % dc_bulk) then
              ! with bulk diffusion
              call this % SDC_GetResidual( l      = l                 &
                                         , t      = t                 &
                                         , dt     = dt                &
                                         , bv_sdc = bv_u_l            &
                                         , mu_sdc = mu_sdc % level(l) &
                                         , nu_sdc = nu_sdc % level(l) &
                                         , u_sdc  = u_l               &
                                         , u0      = u0 % level(l)    &
                                         , g_sdc  = g_l               &
                                         , r_sdc  = r_l               )
            else
              ! without bulk diffusion, μ → z ≡ 0
              call this % SDC_GetResidual( l      = l                 &
                                         , t      = t                 &
                                         , dt     = dt                &
                                         , bv_sdc = bv_u_l            &
                                         , mu_sdc = z % level(l)      &
                                         , nu_sdc = nu_sdc % level(l) &
                                         , u_sdc  = u_l               &
                                         , u0      = u0 % level(l)    &
                                         , g_sdc  = g_l               &
                                         , r_sdc  = r_l               )
            end if

            ! projection & restriction ...........................................

            ! restriction ......................................................

            ! project solution to regularly refined parent elements
            ! w_p = P u_l
            call PrintTransferDivergence( &
              this, u_l, l, m, t, dt, 'fine_before_fc')
            call FC_SpacetimeProjection_3D( this % ml_op_u, this % fc_project &
                                           , l, u_l, w_p                      )
            call PrintTransferDivergence( &
              this, w_p, l-1, m, t, dt, 'coarse_after_fc')

            ! restrict residual in space-time
            ! r_p = R r_l
            call FC_SpacetimeRestriction_3D( this % ml_op_u, l, r_l, r_p )

            ! unweighted parent RHS ............................................
            do e = 1, mesh_p % n_elem
              if (mesh_p % element(e) % adaptation % refinement >= 1000) then
                ! active coarse elements:
                ! g_p = R(g_l - F_l(u_l))
                do i = 0, this % ml_op_u % po_t(l-1)
                  g_p % var(i,1) % val(:,:,:,e,1:4) = &
                  r_p % var(i,1) % val(:,:,:,e,1:4)
                end do
              else
                ! frozen coarse elements:
                ! preserve old coarse solution
                do i = 0, this % ml_op_u % po_t(l-1)
                  w_p % var(i,1) % val(:,:,:,e,1:4) = &
                  u_p % var(i,1) % val(:,:,:,e,1:4)
                end do
              end if
            end do

            ! homogeneous SDC operator .........................................
            ! g_p = F_p(w_p)
            if (this % dc_bulk) then
              call this % SDC_ApplyOperator( l      = l-1                 &
                                           , t      = t                   &
                                           , dt     = dt                  &
                                           , bv_sdc = bv_u_sdc % level(l-1) % var &
                                           , mu_sdc = mu_sdc % level(l-1) &
                                           , nu_sdc = nu_sdc % level(l-1) &
                                           , u_sdc  = w_p                 &
                                           , u0     = u0 % level(l-1)     &
                                           , r_sdc  = r_p                 )
            else
              call this % SDC_ApplyOperator( l      = l-1                 &
                                           , t      = t                   &
                                           , dt     = dt                  &
                                           , bv_sdc = bv_u_sdc % level(l-1) % var &
                                           , mu_sdc = z % level(l-1)      &
                                           , nu_sdc = nu_sdc % level(l-1) &
                                           , u_sdc  = w_p                 &
                                           , u0     = u0 % level(l-1)     &
                                           , r_sdc  = r_p                 )
            end if

            ! g_p = F_p(Pu_l) + R r_l
            do e = 1, mesh_p % n_elem
              if (mesh_p % element(e) % adaptation % refinement >= 1000) then
                do i = 0, this % ml_op_u % po_t(l-1)
                  g_p % var(i,1) % val(:,:,:,e,1:4) = &
                    g_p % var(i,1) % val(:,:,:,e,1:4) &
                  + r_p % var(i,1) % val(:,:,:,e,1:4)

                  ! Start the coarse FAS solve from the projected fine iterate.
                  ! u_p = P u_l
                  u_p % var(i,1) % val(:,:,:,e,1:4) = &
                    w_p % var(i,1) % val(:,:,:,e,1:4)
                end do
              end if
            end do

          end associate

        end do V_DOWN

        ! COARSE :::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

        ! coarse grid solver ...................................................
        if (log_level_multigrid_cycle > 0) then
          !$omp master
          if (this % ins_op(1) % mesh % part == 0) then
            write(*,'(99(G0,X))') 'MLSDC V cycle',m, 'coarse'
          end if
          !$omp end master
        end if

        call this % SDC_Corrector                     &
          ( l        = 1                              &
          , t        = t                              &
          , dt       = dt                             &
          , bv_x_sdc = bv_x_sdc % level(1) % var      &
          , bv_u_sdc = bv_u_sdc % level(1) % var      &
          , u_sdc    = u_sdc    % level(1)            &
          , u0       = u0       % level(1)            &
          , f_s_sdc  = f_s_sdc  % level(1)            &
          , n_sweep  = n_coarse_                      &
          , mu_sdc   = mu_sdc   % level(1)            &
          , nu_sdc   = nu_sdc   % level(1)            &
          , g_sdc    = g_sdc    % level(1)            )

        call PrintTransferDivergence( this, u_sdc % level(1), 1, m, t, dt &
                                    , 'coarse_after_solve'          )

        ! UP :::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

        V_UP: do l = 2, l_top_

          associate( mesh_l => this % ml_op_u % sem(l  ) % mesh &
                   , mesh_p => this % ml_op_u % sem(l-1) % mesh &
                   , u_l    => u_sdc    % level(l  )            &
                   , u_p    => u_sdc    % level(l-1)            &
                   , w_l    => r        % level(l  )            &
                   , w_p    => w        % level(l-1)            &
                   , bv_x_l => bv_x_sdc % level(l  ) % var      &
                   , bv_u_l => bv_u_sdc % level(l  ) % var      )

            if (log_level_multigrid_cycle > 0) then
              if (mesh_l % part == 0) then
                write(*,'(99(G0,X))') 'MLSDC V cycle',m, 'up l =',l
              end if
            end if

            ! prolongation .....................................................

            do i = 0, this % ml_op_u % po_t(l-1)
              do e = 1, mesh_p % n_elem
                if (mesh_p % element(e) % adaptation % refinement >= 1000) then
                   w_p % var(i,1) % val(:,:,:,e,1:4) = &
                   u_p % var(i,1) % val(:,:,:,e,1:4)   &
                 - w_p % var(i,1) % val(:,:,:,e,1:4)
                else
                  w_p % var(i,1) % val(:,:,:,e,1:4) = &
                  u_p % var(i,1) % val(:,:,:,e,1:4)
                end if
              end do
            end do

            call PrintTransferDivergence( &
              this, w_p, l-1, m, t, dt, 'coarse_correction')

            call CF_SpacetimeInterpolation_3D( this % ml_op_u, l-1, w_p, w_l )
            call PrintTransferDivergence( &
              this, w_l, l, m, t, dt, 'fine_correction')

            do i = 0, this % ml_op_u % po_t(l)
              do c = 1, 4 !3
              do e = 1, mesh_l % n_elem_active
                 ! correct active elements
                 u_l % var(i,1) % val(:,:,:,e,c) = &
                 u_l % var(i,1) % val(:,:,:,e,c)   &
               + w_l % var(i,1) % val(:,:,:,e,c)
              end do
              end do

              do c = 1, 4
              do e = mesh_l % n_elem_active + 1, mesh_l % n_elem
                ! update frozen elements
                u_l % var(i,1) % val(:,:,:,e,c) = &
                w_l % var(i,1) % val(:,:,:,e,c)
              end do
              end do
            end do

            ! Preserve the IVP left endpoint. For Lobatto/equidistant nodes,
            ! m=0 is fixed and is not an SDC unknown; coarse corrections must
            ! never modify it. RR has no collocation node at the left endpoint.
            if (this % ml_op_u % sdc(l) % nodes /= 'RR') then
              u_l % var(0,1) % val = u0 % level(l) % val
            end if

            call PrintTransferDivergence( &
              this, u_l, l, m, t, dt, 'fine_after_update')

            ! post-smoothing ...................................................

            ! post_smooth controls only the last post-sweep on the finest level.
            if (post_smooth_ .or. l /= l_top_ .or. m /= n_cyc_) then

              call this % SDC_Corrector( l        = l                  &
                                       , t        = t                  &
                                       , dt       = dt                 &
                                       , bv_x_sdc = bv_x_l             &
                                       , bv_u_sdc = bv_u_l             &
                                       , u_sdc    = u_l                &
                                       , u0       = u0 % level(l)      &
                                       , f_s_sdc  = f_s_sdc % level(l) &
                                       , n_sweep  = 1                  &
                                       , mu_sdc   = mu_sdc  % level(l) &
                                       , nu_sdc   = nu_sdc  % level(l) &
                                       , g_sdc    = g_sdc   % level(l) )

            end if

            call PrintTransferDivergence( &
              this, u_l, l, m, t, dt, 'fine_after_post')

          end associate

        end do V_UP

      end do V_OUTER

      !$omp master
      deallocate(r, w, z, g_sdc)
      !$omp end master

    end associate

  end subroutine MG_V_Cycle

  !=============================================================================

end submodule MP_MG_V_Cycle
