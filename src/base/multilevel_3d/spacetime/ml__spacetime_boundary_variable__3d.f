!> summary:  3D multilevel spacetime boundary variable
!> author:   Erik Pfister
!> date:     2026/05/19
!> license:  Institute of Fluid Mechanics, TU Dresden, 01062 Dresden, Germany
!===============================================================================

module ML__Spacetime_Boundary_Variable__3D
  use Boundary_Variable__3D
  use ML__Spacetime_Operators__3D
  implicit none
  private

  public :: ML_SpacetimeBoundaryVariable_3D
  public :: SpacetimeBoundaryVariableArray_3D

  !-----------------------------------------------------------------------------
  !> Array comprising variables on all boundaries and SDC nodes on one mesh level

  type SpacetimeBoundaryVariableArray_3D
    type(BoundaryVariable_3D), allocatable :: var(:,:) !< variables per boundary and SDC node
  end type SpacetimeBoundaryVariableArray_3D

  !-----------------------------------------------------------------------------
  !> 3D multilevel spacetime boundary variable
  !>
  !> The values are accessed via
  !>
  !>     bv % level(l) % var(b,m) % val
  !>
  !> where
  !>
  !>   - `1 ≤ l ≤ l_top`: level
  !>   - `1 ≤ b ≤ n_bound(l)`: boundary ID
  !>   - `0 ≤ m ≤ n_sub(l)`: SDC node ID

  type ML_SpacetimeBoundaryVariable_3D
    type(SpacetimeBoundaryVariableArray_3D), allocatable :: level(:)
      !< boundary variables per level
  contains
    procedure :: Init => Init_ML_SpacetimeBoundaryVariable_3D
  end type ML_SpacetimeBoundaryVariable_3D

contains

  !-----------------------------------------------------------------------------
  !> Initialize multilevel spacetime boundary variable with nc components
  !>
  !> The optional argument `l_top` can be passed to restrict the top level to a
  !> value lower than `size(ml_op%sem)`.

  subroutine Init_ML_SpacetimeBoundaryVariable_3D(this, ml_op, nc, l_top)
    class(ML_SpacetimeBoundaryVariable_3D), intent(inout) :: this
    class(ML_SpacetimeOperators_3D),        intent(in)    :: ml_op
    integer,                                intent(in)    :: nc
    integer,                      optional, intent(in)    :: l_top

    integer :: b, l, m, l_top_

    if (allocated(this%level)) deallocate(this%level)

    if (present(l_top)) then
      l_top_ = min(size(ml_op%sem), l_top)
    else
      l_top_ = size(ml_op%sem)
    end if

    allocate(this%level(l_top_))

    do l = 1, size(this%level)

      allocate(this % level(l) % var( ml_op % sem(l) % mesh % n_bound &
                                    , 0:ml_op % sdc(l) % n_sub        ))

      do m = 0, ml_op % sdc(l) % n_sub
      do b = 1, ml_op % sem(l) % mesh % n_bound
        call this % level(l) % var(b,m) %                   &
                 Init( ml_op % sem(l) % mesh % boundary(b)  &
                     , ml_op % sem(l) % std_op % po         &
                     , nc                                   )
      end do
      end do

    end do

  end subroutine Init_ML_SpacetimeBoundaryVariable_3D

  !=============================================================================

end module ML__Spacetime_Boundary_Variable__3D
