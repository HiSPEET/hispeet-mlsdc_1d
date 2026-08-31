!> summary:  SDC residual for incompressible flow
!> author:   Erik Pfister
!> date:     2026/05/04
!> license:  Institute of Fluid Mechanics, TU Dresden, 01062 Dresden, Germany
!===============================================================================

submodule (ML__INS__SDC__3D) MP_GetResidual
  
  use Kind_Parameters
  use Constants
  use Array_Assignments

  use Trace_Operators__3D
  use TPO__Div__3D,  only: TPO_Div
  use TPO__Grad__3D, only: TPO_Grad
  implicit none

contains

  !-----------------------------------------------------------------------------
  !> SDC residual for incompressible flow
  !>
  !> Skipping `bv` yields the homogeneous operator

  module subroutine SDC_GetResidual( this, l, t, dt, bv_sdc, mu_sdc  &
                                   , nu_sdc, u_sdc, u0, g_sdc, r_sdc )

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

    class(SpacetimeVariable_3D), optional, intent(in) :: mu_sdc
    !< μ, kinematic bulk viscosity

    class(SpacetimeVariable_3D), optional, intent(in) :: nu_sdc
    !< ν, kinematic shear viscosity

    class(SpacetimeVariable_3D), intent(in) :: u_sdc
    !< u = [v, p], velocity and pressure

    class(MeshVariable_3D), intent(in) :: u0
    !< initial values

    class(SpacetimeVariable_3D), intent(in) :: g_sdc
    !< FAS RHS

    class(SpacetimeVariable_3D), intent(inout) :: r_sdc
    !< result

    ! local variables ..........................................................

    integer :: m, n_sub, po_t

    ! operator application .....................................................
    call this % SDC_ApplyOperator( l      = l      &
                                 , t      = t      &
                                 , dt     = dt     &
                                 , bv_sdc = bv_sdc &
                                 , mu_sdc = mu_sdc &
                                 , nu_sdc = nu_sdc &
                                 , u_sdc  = u_sdc  &
                                 , u0     = u0     &
                                 , r_sdc  = r_sdc  )

    ! residual assembly ........................................................

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! r(0)???

    n_sub = this % ml_op_u % sdc(l) % n_sub
    po_t  = this % ml_op_u % po_t(l)

    !do m = 1, n_sub
    do m = 0, po_t

      associate( r_m => r_sdc % var(m,1) % val &
               , g_m => g_sdc % var(m,1) % val )

        r_m = g_m - r_m

      end associate

    end do

  end subroutine SDC_GetResidual

  !=============================================================================

end submodule MP_GetResidual

