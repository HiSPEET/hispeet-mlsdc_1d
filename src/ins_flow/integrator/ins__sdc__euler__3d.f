!> summary:  Euler SDC for incompressible flows
!> author:   Erik Pfister
!> date:     2025/05/19
!> license:  Institute of Fluid Mechanics, TU Dresden, 01062 Dresden, Germany
!>
!> @note
!>   - The present version implements the IMEX Euler SDC method
!===============================================================================

module INS__SDC__Euler__3D
  use Kind_Parameters
  use Constants
  use Spectral_Deferred_Correction
  use Array_Assignments
  use XMPI

  use TPO__Div__3D
  use TPO__Grad__3D
  use Trace_Operators__3D
  use Element_Face_Transfer_Buffer__3D
  use Boundary_Variable__3D

  use INS__Integrator__3D
  use INS__Integrator__Euler__3D

  use INS__Problem__3D
  use INS__Operator__3D

  use Error_Estimator__3D
  use Standard_Element_Operators__1D

!TODO:  - MLSDC
!       - OpenMP
!       - MPI
!       - TINT Options

  implicit none
  private

  public :: INS_SDC_Euler_3D
  public :: INS_SDC_Euler_Options_3D

  !-----------------------------------------------------------------------------
  !> Euler method for incompressible flows

  type, extends(SDC_Method) :: INS_SDC_Euler_3D
    
    class(INS_Problem_3D),  pointer :: problem => null() !< flow problem
    class(INS_Operator_3D), pointer :: ins_op  => null() !< INS operators
 
    character(len=80) :: name = ''  !< time-integrator name

  contains
    procedure :: TimeStep   ! predictor + several sweeps
    procedure :: Init_INS_SDC_Euler_3D
    ! internal
    procedure :: PrepSweep  ! for next sweep: f_c, f_d, ∇p ahead sweep
    procedure :: PrepStep   ! for next subinterval: compute f_stokes
  end type INS_SDC_Euler_3D

  ! constructor
  interface INS_SDC_Euler_3D
    module procedure New_INS_SDC_Euler_3D
  end interface

  !-----------------------------------------------------------------------------
  !> Type for providing Euler SDC options (none, so far)

  type, extends(SDC_Options) :: &
    INS_SDC_Euler_Options_3D
  contains
    procedure :: Bcast => Bcast_INS_SDC_Euler_Options
  end type INS_SDC_Euler_Options_3D

contains

  ! NB: predictor already applied outside

  ! Initialization:
  !   - optionally apply MLSDC RHS

  !-----------------------------------------------------------------------------
  !> Constructor for objects of type INS_SDC_Euler_3D

  function New_INS_SDC_Euler_3D(problem, ins_op, sdc_opt) result(this)
    class(INS_Problem_3D),            intent(in) :: problem
    class(INS_Operator_3D),           intent(in) :: ins_op
    class(INS_SDC_Euler_Options_3D),  intent(in) :: sdc_opt
    type(INS_SDC_Euler_3D) :: this

    call Init_INS_SDC_Euler_3D(this, problem, ins_op, sdc_opt)

  end function New_INS_SDC_Euler_3D

   !=============================================================================
   ! INS_SDC_3D: type-bound procedures

   !-----------------------------------------------------------------------------
   !> Initialization of SDC Euler object

   subroutine Init_INS_SDC_Euler_3D(this, problem, ins_op, sdc_opt)
     class(INS_SDC_Euler_3D),        intent(inout) :: this
     class(INS_Problem_3D),   target, intent(in)   :: problem
     class(INS_Operator_3D),  target, intent(in)   :: ins_op
     class(SDC_Options), intent(in)                :: sdc_opt

     this % problem => problem
     this % ins_op  => ins_op

     this % name = 'Euler SDC method'

     ! parent type initialization ...............................................

     !!! OPTIONS:
     !!! tint= ...
     call this % Init_SDC_Method(sdc_opt)

   end subroutine Init_INS_SDC_Euler_3D
  
  !-----------------------------------------------------------------------------
  !> Execution of an Euler SDC time step

  subroutine TimeStep(this, t, dt, u)
    class(INS_SDC_Euler_3D), intent(inout) :: this
    real(RNP),             intent(inout) :: t            !< time t₀ → t
    real(RNP),             intent(in)    :: dt           !< step size ∆t = t-t₀
    real(RNP), contiguous, intent(inout) :: u(:,:,:,:,:) !< u(x,t₀) → u(x,t)

    ! internal variables .......................................................

    real(RNP), allocatable, save :: t_sdc   (:)            ! sub-time points
    real(RNP), allocatable, save :: u_sdc   (:,:,:,:,:,:) 
    real(RNP), allocatable       :: v_sdc   (:,:,:,:,:,:)  ! for embedded error
    real(RNP), allocatable, save :: f_c_sdc (:,:,:,:,:,:)  ! convection term
    real(RNP), allocatable, save :: h_d_sdc (:,:,:,:,:,:)  ! viscous diffusion term
    real(RNP), allocatable, save :: h_c_sdc (:,:,:,:,:,:)  ! 
    real(RNP), allocatable, save :: f_s_sdc (:,:,:,:,:,:)  ! source term / RHS
    real(RNP), allocatable, save :: h_p_sdc (:,:,:,:,:,:)  ! negative pressure gradient
    real(RNP), allocatable, save :: f_ho_sdc(:,:,:,:,:,:)  ! high order RHS
    real(RNP), allocatable, save :: f_stokes(:,:,:,:,:,:)  ! RHS Stokes Solver
    real(RNP), allocatable, save :: mu_sdc  (:,:,:,:,:)    ! variable bulk diffusivity μ
    real(RNP), allocatable, save :: nu_sdc  (:,:,:,:,:)    ! variable shear diffusivity ν
    real(RNP), allocatable, save :: s       (:,:,:,:,:)    ! High order SDC term
    real(RNP), allocatable, save :: h       (:,:,:,:,:)    ! Low order SDC term

    ! boundary points and values
    type(BoundaryVariable_3D), allocatable, save :: bv_x_sdc(:,:), bv_u_sdc(:,:)

    class(INS_Integrator_3D), allocatable, save :: ins_ti
    type(INS_Integrator_Euler_Options_3D)       :: ins_ti_euler_opt

    ! control
    logical, save :: first

    ! auxiliary
    integer   :: b, np, po, m, n, l, j, ne
    integer   :: n_sub, n_sweep
    real(RNP), allocatable :: dt_m(:)
    real(RNP), allocatable :: w(:,:,:,:,:)
    real(RNP) :: t_m

    ! error estimation
    type(ErrorEstimator_3D) :: estimator
    type(StandardElementOperators_1D) :: seop
    real(RNP), allocatable :: VL_inv_s(:,:)
    real(RNP), allocatable :: VL_inv_t(:,:)
    real(RNP), allocatable :: we(:)
    real(RNP)              :: err_est_s, err_est_t

    associate( problem => this % problem        &
             , w_nn    => this % w_nn           &
             , mesh    => this % ins_op % mesh  &
             , sem_u   => this % ins_op % sem_u &
             , ins_op  => this % ins_op         )

      ! initialization .........................................................

      po = ins_op % eop_u % po
      np = ins_op % eop_u % po + 1
      n_sub   = this % n_sub
      n_sweep = this % n_sweep
      allocate(t_sdc(0:n_sub), source = ZERO)
      allocate(dt_m(n_sub), source = ZERO)
      t_sdc (0:n_sub) = this % SubintervalPoints(t, dt)
      dt_m = t_sdc(1:n_sub)-t_sdc(0:n_sub-1)

      !$omp master
      !???????????????????????
      if (allocated(f_s_sdc)) then
        if (any(shape(f_s_sdc(:,:,:,:,1:3,:)) /= shape(u_sdc(:,:,:,:,1:3,:)))) then
          deallocate(h_p_sdc, h_d_sdc, f_c_sdc, f_s_sdc, t_sdc, dt_m)
          deallocate(s, h, f_stokes, u_sdc)
          deallocate(bv_x_sdc, bv_u_sdc)!, bv_v, bv_p, bv_dp)
          if (allocated(mu_sdc)) deallocate(mu_sdc)
          if (allocated(nu_sdc)) deallocate(nu_sdc)
        end if
      end if

      !??????????????????????
      if (allocated(f_s_sdc)) then

        first = abs(t_sdc(0) - t_sdc(n_sub)) > epsilon(ONE)

      else

        first = .true.

        allocate( s       (np, np, np, mesh % n_elem, 3)         , source = ZERO )
        allocate( h       (np, np, np, mesh % n_elem, 3)         , source = ZERO )
        allocate( u_sdc   (np, np, np, mesh % n_elem, 4, 0:n_sub), source = ZERO )
        allocate( v_sdc   (np, np, np, mesh % n_elem, 4, 0:n_sub), source = ZERO )
        allocate( f_c_sdc (np, np, np, mesh % n_elem, 3, 0:n_sub), source = ZERO )
        allocate( h_d_sdc (np, np, np, mesh % n_elem, 3, 0:n_sub), source = ZERO )
        allocate( h_c_sdc (np, np, np, mesh % n_elem, 3, 0:n_sub), source = ZERO )
        allocate( f_s_sdc (np, np, np, mesh % n_elem, 3, 0:n_sub), source = ZERO )
        allocate( h_p_sdc (np, np, np, mesh % n_elem, 3, 0:n_sub), source = ZERO )
        allocate( f_ho_sdc(np, np, np, mesh % n_elem, 3, 0:n_sub), source = ZERO )
        allocate( f_stokes(np, np, np, mesh % n_elem, 3, 0:n_sub), source = ZERO )

        !!!!!!!!!!!!!!!!!!!!!!
        !if (problem % HasVariableProperties()) then
          allocate( mu_sdc(np, np, np, mesh % n_elem, 0:n_sub), source = this%ins_op%mu_0 )
          allocate( nu_sdc(np, np, np, mesh % n_elem, 0:n_sub), source = ZERO )
        !end if

        allocate(bv_x_sdc (mesh % n_bound,0:n_sub) )
        allocate(bv_u_sdc (mesh % n_bound,0:n_sub) )
        do b = 1, mesh % n_bound
          do m = 0,n_sub
            call bv_x_sdc(b,m) % Init(mesh % boundary(b), po, nc = 3)
            call bv_u_sdc(b,m) % Init(mesh % boundary(b), po, nc = 4)
            call bv_x_sdc(b,m) % Extract(sem_u % metrics % x)
          end do
        end do
      end if

      !$omp end master
      !$omp barrier

      ! initial solution (e.g. predictor) ......................................


      !!! CASES
      ins_ti = INS_Integrator_Euler_3D(problem, ins_op, ins_ti_euler_opt)
      !!!
      

      ! Initial values
      call SetArray(u_sdc(:,:,:,:,:,0), u(:,:,:,:,:), multi=.true.)
      
      allocate(w(np, np, np, mesh % n_elem, 4), source = ZERO)
      call SetArray(w(:,:,:,:,:), u_sdc(:,:,:,:,:,0), multi=.true.)
      do m = 1, n_sub
        t_m = t_sdc(m-1)
        call ins_ti % TimeStep(t_m, dt_m(m), w)
        call SetArray(u_sdc(:,:,:,:,:,m), w(:,:,:,:,:), multi=.true.)
      end do
      deallocate(w)

      ! initial values for k = 0 ..............................................

      ! BC at sub-time steps...................................................

      ! fetch required boundary values at t_0
      do b = 1, mesh % n_bound
        do m = 0, n_sub
          select case(problem % bc_v(b))
          case('D')
            call problem % GetBoundaryValues( b, bv_x_sdc(b,m)%val, t_sdc(m) &
                                            , bv_u_sdc(b,m)%val              )
          end select
        end do
      end do

      do m = 0, n_sub
        call problem % GetExternalSources( sem_u % metrics % x, t_sdc(m) &
                                         , f_s_sdc(:,:,:,:,:,m)          )
      end do

      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !if (ins_op % HasVariableViscosity()) then
        call ins_op % GetVariableViscosity( t_sdc(0), u_sdc(:,:,:,:,:,0)        &
                                          , mu_sdc(:,:,:,:,0), nu_sdc(:,:,:,:,0))
      !!!!!!!!!!!!!!!!!!!!!!!!!!!1
      !end if

      !f_c at m = 0
      call this % PrepStep( 0                            &
                          , mu   = mu_sdc(:,:,:,:,0)     &
                          , nu   = nu_sdc(:,:,:,:,0)     &
                          , bv_u = bv_u_sdc(:,0)         &
                          , u    = u_sdc   (:,:,:,:,:,0) &
                          , f_c  = f_c_sdc (:,:,:,:,:,0) )

      ! correction sweeps ......................................................

      Sweeps: do n = 1, n_sweep

        h_c_sdc  = ZERO
        h_d_sdc  = ZERO
        f_ho_sdc = ZERO
        ! u^{k-1} →  h^{k-1}, s^{k-1}
        do m = 0, n_sub

          !!!!!!!!!!!!!
          ! update viscosity for next supb-time step 
          !  if (problem % HasVariableProperties()) then
          !      call problem % GetViscosity( sem_u % metrics % x, t_sdc(m)        &
          !                                 , u_sdc(:,:,:,:,:,m), nu_sdc(:,:,:,:,m))
          ! end if
          call ins_op % GetVariableViscosity( t_sdc(m), u_sdc(:,:,:,:,:,m)        &
                                            , mu_sdc(:,:,:,:,m), nu_sdc(:,:,:,:,m))

          call this % PrepSweep( m        = m                     &
                               , mu       = mu_sdc(:,:,:,:,m)     & !!!!!m-1 and m needed
                               , nu       = nu_sdc(:,:,:,:,m)     & !!!!!m-1 and m needed
                               , bv_u     = bv_u_sdc(:,m)         &
                               , u        = u_sdc   (:,:,:,:,:,m) &
                               , h_d      = h_d_sdc (:,:,:,:,:,m) &
                               , h_p      = h_p_sdc (:,:,:,:,:,m) &
                               , h_c      = h_c_sdc (:,:,:,:,:,m) &
                               , f_ho     = f_ho_sdc(:,:,:,:,:,m) )
        end do

        !!! Not right for GLL, only for RR (n_col) 
        do m = 1, n_sub
          s = 0.
          h = 0.
          do l = 0, n_sub
            if(this % nodes == 'RR' .and. l==0) cycle
            ! uses values from previous sweep 
            s(:,:,:,:,:) = s(:,:,:,:,:)           &
                         + dt * w_nn(m,l)         &
                         * (f_ho_sdc(:,:,:,:,:,l) &
                         +  f_s_sdc (:,:,:,:,:,l) )
          end do
          ! uses values from previous sweep
          h(:,:,:,:,:) = dt_m(m) * (h_c_sdc(:,:,:,:,:,m-1) &
                                 +  h_d_sdc(:,:,:,:,:,m  ) &
                                 +  h_p_sdc(:,:,:,:,:,m  ) )

          ! corrector sub steps ..................................................
      
          f_stokes(:,:,:,:,:,m) = 1/dt_m(m) * (u_sdc  (:,:,:,:,1:3,m-1)  &
                                            +  s      (:,:,:,:,:      )  &
                                            -  h      (:,:,:,:,:      )) &
                                            +  f_c_sdc(:,:,:,:,:,m-1)

          ! extrapolation-projection-diffusion step 
          call ins_op % StokesSolver( dt_m(m)                        &
                                    , f_stokes(:,:,:,:,:,m)          &
                                    , bv_u_sdc(:,m)                  &
                                    , mu_sdc(:,:,:,:,m)              &
                                    , nu_sdc(:,:,:,:,m)              &
                                    , u_sdc(:,:,:,:,:,m)             ) 
          
          ! compute m-1 for next sub-step
          call this % PrepStep( m                            &
                              , mu   = mu_sdc(:,:,:,:,m)     &
                              , nu   = nu_sdc(:,:,:,:,m)     &
                              , bv_u = bv_u_sdc(:,m)         &
                              , u    = u_sdc   (:,:,:,:,:,m) &
                              , f_c  = f_c_sdc (:,:,:,:,:,m) )
      
        end do

        if (n==(n_sweep-1)) then
          v_sdc = u_sdc
        end if

      end do Sweeps

      u = u_sdc(:,:,:,:,:,n_sub)
      t = t + dt

     ! Proto error estimation .................................................
     ! TODO: - exakte Loesung beschaffen und vergleichen
     !       - embedded error in ErrEst3D implentieren und testen 
     !       - vl_inv zeugs in init machen
     allocate(VL_inv_s(0:po,0:po))
     we = ins_op % eop_u % w
     call ins_op % eop_u % Get_Inverse_Legendre_VDM(VL_inv_s)

     allocate(VL_inv_t(0:n_sub,0:n_sub))
     seop = StandardElementOperators_1D(n_sub, this % nodes)
     call seop % Get_Inverse_Legendre_VDM(VL_inv_t)

     ne = ubound(u_sdc, 4)
     err_est_s = ZERO
     err_est_t = ZERO
     do j = 1, 1 !ne
       call estimator % Error_Est_3D(u_sdc(:,:,:,j,4,:), v_sdc(:,:,:,j,4,:), 4, 2, &
                                     this%nodes, VL_inv_s, VL_inv_s, &
                                     VL_inv_s, VL_inv_t, we, we, we)
       err_est_s = err_est_s + estimator % err_est_s ** 2
       err_est_t = err_est_t + estimator % err_est_t ** 2
     end do

     write(*,*) "spatial error = ", sqrt(err_est_s)
     write(*,*) "temporal error = ", sqrt(err_est_t)
    

     ! cleanup ................................................................

     !??????????????????????
     !if (present(standby)) then
     !  if (standby) return
     !end if

     !$omp master
     deallocate(h_p_sdc, f_c_sdc, h_d_sdc, f_s_sdc, t_sdc, dt_m)
     deallocate(s, h, f_ho_sdc, f_stokes, u_sdc, h_c_sdc)
     deallocate(bv_x_sdc, bv_u_sdc)!, bv_v, bv_p, bv_dp)
     if (allocated(mu_sdc)) deallocate(mu_sdc)
     if (allocated(nu_sdc)) deallocate(nu_sdc)
     !$omp end master

   end associate

   end subroutine TimeStep

   !-----------------------------------------------------------------------------
   !> Preperations before sub-time step
   ! f_stokes_{m}^{k} = f(f_c_{m-1}^{k}, v_{m-1}^{k}) 
   ! f_c_{m-1}^{k} = f(v_{m-1}^{k})
   subroutine PrepStep( this, m, mu, nu  &
                      , bv_u, u, f_c     )
     class(INS_SDC_Euler_3D),   intent(inout) :: this
     integer,                   intent(in)    :: m           !< sub-time point
     real(RNP), contiguous,     intent(in)    :: mu(:,:,:,:) !<variable bulk diffusivity μ
     real(RNP), contiguous,     intent(in)    :: nu(:,:,:,:) !<variable shear diffusivity v
     type(BoundaryVariable_3D), intent(in)    :: bv_u(:)
     real(RNP), contiguous,     intent(in)    :: u   (:,:,:,:,:)  ! 
     real(RNP), contiguous,     intent(out)   :: f_c (:,:,:,:,:)  ! convection term

     ! internal variables .......................................................

     real(RNP), allocatable, save :: inv_mm(:,:,:,:) ! inverse diagonal mass matrix
     real(RNP), allocatable, save :: vp (:,:,:,:,:)  ! outer velocity traces v⁺
     real(RNP), allocatable, save :: sp (:,:,:,:,:)  ! outer viscous flux traces s⁺

     ! auxiliary
     integer   :: e, d, np

     associate( mesh    => this % ins_op % mesh  &
              , n_sub   => this % n_sub          &
              , sem_u   => this % ins_op % sem_u &
              , problem => this % problem        &
              , ins_op  => this % ins_op         &
              , v       => u(:,:,:,:,1:3)        )

       np = ins_op % eop_u % po + 1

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
         call ins_op % GetConvectionTerm(v, vp, f_c)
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

   subroutine PrepSweep( this, m, mu, nu, bv_u  &
                       , u, h_d, h_p, h_c, f_ho )
     class(INS_SDC_Euler_3D), intent(inout)   :: this
     integer,                   intent(in)    :: m               !< sub-time point
     real(RNP), contiguous,     intent(in)    :: mu(:,:,:,:)     !< variable bulk diffusivity μ
     real(RNP), contiguous,     intent(in)    :: nu(:,:,:,:)     !< variable shear diffusivity v
     type(BoundaryVariable_3D), intent(in)    :: bv_u(:)         !
     real(RNP), contiguous,     intent(in)    :: u  (:,:,:,:,:)  ! 
     real(RNP), contiguous,     intent(out)   :: h_d (:,:,:,:,:) !  viscous diffusion term
     real(RNP), contiguous,     intent(out)   :: h_p (:,:,:,:,:) !  negative pressure gradient
     real(RNP), contiguous,     intent(out)   :: h_c (:,:,:,:,:)
     real(RNP), contiguous,     intent(out)   :: f_ho(:,:,:,:,:) !  high order RHS

     ! internal variables .......................................................

     real(RNP), allocatable, save :: inv_mm(:,:,:,:)   ! inverse diagonal mass matrix
     real(RNP), allocatable, save :: vp    (:,:,:,:,:) ! outer velocity traces v⁺
     real(RNP), allocatable, save :: sp    (:,:,:,:,:) ! outer viscous flux traces s⁺
     real(RNP), allocatable, save :: pp    (:,:,:,:)   ! outer pressure traces p⁺

     ! auxiliary
     integer :: e, d, np
     logical :: calc_p  

     associate( v       => u(:,:,:,:,1:3)        &
              , p       => u(:,:,:,:,4  )        &
              , n_sub   => this % n_sub          &
              , mesh    => this % ins_op % mesh  &
              , sem_u   => this % ins_op % sem_u &
              , problem => this % problem        &
              , ins_op  => this % ins_op         )

       np = ins_op % eop_u % po + 1

       allocate( inv_mm (np, np, np, mesh % n_elem   ), source = ZERO )
       allocate( vp     (np, np,  6, mesh % n_elem, 3), source = ZERO )
       allocate( sp     (np, np,  6, mesh % n_elem, 3), source = ZERO )
       allocate( pp     (np, np,  6, mesh % n_elem)   , source = ZERO )
 
       ! inverse diagonal mass matrix
       call sem_u % Get_DG_DiagonalMassMatrix(inv_mm)
       inv_mm = 1 / inv_mm

       ! RHS ....................................................................

       ! diffusion term f_ho_m = f_d_m
       !!!!!!!!!! WELCHE mu, nu ?????????? !!!!!!!!!!!!!!!!!!!
       call ins_op % GetDiffusionTerm( mu, nu, v, vp, sp, f_ho, bv_u  &
                                     , xout = .true., form = 1        )
       
       ! diffusion term f_d_m for h
       call ins_op % GetDiffusionTerm( mu, nu, v, vp, sp, h_d, bv_u  &
                                     , xout = .true., form = 0       )
    !                                 , xout = .true., form = 2       )

       ! convection term f_ho_m = f_d_m + f_c_m
       if (problem % stokes) then
          call SetArray(h_c, ZERO, multi = .true.)
       else
          call GetOuterVectorTraces_3D(mesh, v, vp)
          call ins_op % GetConvectionTerm(v, vp, h_c)
       end if
       f_ho = f_ho + h_c

       calc_p = .false.
       ! pressure term
       if(calc_p) then
         ! compute f_p_m = - grad_p_m
         call GetOuterTraces_3D(mesh, p, pp)
         call TPO_Grad(ins_op % eop_u, ins_op % sem_u, p, pp, h_p)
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
   ! TBP of INS_SDC_Euler_Options_3D

   !-----------------------------------------------------------------------------
   !> MPI broadcasting of Euler SDC options
   ! TBD

   subroutine Bcast_INS_SDC_Euler_Options(this, root, comm)
     class(INS_SDC_Euler_Options_3D), intent(inout) :: this
     integer,        intent(in) :: root !< rank of broadcast root
     type(MPI_Comm), intent(in) :: comm !< MPI communicator

     call this % SDC_Options % Bcast(root, comm)

   end subroutine Bcast_INS_SDC_Euler_Options


end module INS__SDC__Euler__3D
