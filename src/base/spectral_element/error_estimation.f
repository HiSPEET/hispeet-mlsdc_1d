!> summary: Error Estimator
!> author:  Matti Schulze, Erik Pfister
!> date:    2024/11/19
!> license: Institute of Fluid Mechanics, TU Dresden, 01062 Dresden, Germany
!>
!> Error estimator for 1D
!> Evaluates L2 error
!>
!> TODO: - documentation
!=====================================================

module Error_Estimator
  use Kind_Parameters, only: RNP
  use Constants,       only: ZERO
  use CG__Element_Operators__1D
  use Standard_Element_Operators__1D
  use, intrinsic :: ieee_arithmetic

  implicit none
  private

  type, public :: ErrorEstimator
    real(RNP)  :: err_est
    real(RNP)  :: trunc_x, trunc_y
    real(RNP)  :: quad_x,  quad_y

  contains
    procedure  :: Error_Est_1D
  end type ErrorEstimator

contains

  !-----------------------------------------------------------------------------
  !> Error estimator 1D

  subroutine Error_Est_1D(this, u, N, decay, quad, temporal, nodes, VL_inv)
    class(ErrorEstimator), intent(inout) :: this
    real(RNP),    intent(in) :: u(:)
    integer,      intent(in) :: N, decay
    logical,      intent(in) :: quad, temporal
    character(2), intent(in) :: nodes
    real(RNP),    intent(in) :: VL_inv(:,:)
    integer                  :: px

    px = size(u) - 1    

    ! Legendre coefficients u_le = VL_inv * u
    this % err_est = Error_1D( matmul(VL_inv, u), px, decay &
                             , N, quad, temporal, nodes  )

  end subroutine

  !-----------------------------------------------------------------------------
  !> Compute truncation error

  function Calculate_truncation_error(px, py, N, decay, u_le, nodes) result(trunc)
    integer,      intent(in) :: px, py
    integer,      intent(in) :: N
    integer,      intent(in) :: decay
    real(RNP),    intent(in) :: u_le(0:px,0:py)
    character(2), intent(in) :: nodes
    real(RNP), allocatable   :: int_x(:), int_y(:)
    real(RNP)                :: trunc(2), errest
    integer                  :: i
        
    ! Line-by-line Integration

    ! Set of 1D Spectra in x direction (line-by-line)
    allocate(int_x(0:py))
    errest = 0
    do i = 0, py
      errest = Error_1D(abs(u_le(:,i)),px,decay,N,.false.,.false.,nodes)
      !write(*,*) 'new int_x: ', errest
      int_x(i) = errest**2
      errest = 0
    end do

    ! Set of 1D Spectra in y direction (line-by-line)
    allocate(int_y(0:px))
    errest = 0
    do i = 0, px
      errest = Error_1D(abs(u_le(i,:)),py,decay,N,.false.,.true.,nodes)
      !write(*,*) 'new int_y: ', errest
      int_y(i) = errest**2
      errest = 0
    end do
        
    ! Sum with weights:
    ! x-direction (space)
    trunc(1) = 0
    do i = 0,py
      trunc(1) = trunc(1) + int_x(i) * 2/(2*i+1)
    end do

    ! y-direction (time)
    trunc(2) = 0
    do i = 0,px
      trunc(2) = trunc(2) + int_y(i) * 2/(2*i+1)
    end do

  end function Calculate_truncation_error

  !-----------------------------------------------------------------------------
  !> Compute 1D error estimate
  
  function Error_1D( u_le, px, decay, N, quad, temporal, nodes) & 
                     result(err_est)

    real(RNP),    intent(in) :: u_le(:)
    integer,      intent(in) :: px, decay, N
    logical,      intent(in) :: quad
    logical,      intent(in) :: temporal
    character(2), intent(in) :: nodes
    real(RNP), allocatable   :: u_le_filt(:)
    integer,   allocatable   :: indices(:)
    logical,   allocatable   :: mask(:)
    real(RNP)                :: c, sigma
    real(RNP)                :: sum_x, sum_y, sum_xx, sum_xy
    real(RNP)                :: x(N), y(N)
    real(RNP)                :: err_est
    integer                  :: i, p_fit

    !---------------------------------------------------------------------------
    !> Filter
  
    allocate(mask(size(u_le)))

    ! Filter if right coefficient is larger (alternating) 
    ! except for last coefficient.
    ! 1E6: check if last coefficient is significantly smaller 
    ! than the one to the left.

    mask(size(u_le)) = abs(u_le(size(u_le)))*1E6 >= abs(u_le(size(u_le)-1))
    do i = size(u_le)-1, 1, -1
      ! 1E2 to allow slight tolerance in oscillation 
      mask(i) = abs(u_le(i))*1E2 > abs(u_le(i+1)) 
    end do

    u_le_filt = pack(abs(u_le), mask)
    indices = pack([(i, i=0, size(u_le)-1)], mask)

    ! If filtered array too small: 
    ! use Henderson / Willyard estimation and return
    if (size(u_le_filt) < N) then
      err_est = sqrt( 2*u_le_filt(size(u_le_filt))**2 / &
                    ( 2*indices(size(indices)) + 1)     )
      return
    end if

    !---------------------------------------------------------------------------
    !>  Least Squares Fit 

    select case(decay)
    ! exponential
    case(1)
      x = real(indices(size(indices)-N+1 : size(indices)))
    ! algebraic
    case(2)
      x = log(real(indices(size(indices)-N+1 : size(indices))))
    end select

    ! 2û²/(2i+1) ≈ c * exp(-σ * i)
    y = log(2*u_le_filt(size(u_le_filt)-N+1 : size(u_le_filt))**2 / &
      ( 2*real(indices(size(indices)-N+1 : size(indices)))+1)       )

    sum_x  = sum(x)
    sum_y  = sum(y)
    sum_xx = sum(x**2)
    sum_xy = sum(x*y)
    
    ! y = mx + n
    ! Fit for m=-σ and n=ln(c) and transform back
    sigma = (N*sum_xy - sum_x*sum_y) / (N*sum_xx - sum_x**2)
    c     = exp((sum_y - sigma * sum_x) / N)
    sigma = abs(sigma)
    if (ieee_is_nan(sigma) .OR. ieee_is_nan(c)) then
      err_est = sqrt( 2*u_le_filt(size(u_le_filt))**2 / &
                    ( 2*indices(size(indices))+1)       )
      return
    end if

    !--------------------------------------------------------------------------- 
    !> Final calculation 
     
    ! 2û²/(2i+1) ≈ c * exp(-σ * i)
    ! ε = (c/σ * exp(-σ*(po+1)) + 2upo²/(2*po+1))^0.5 for exponential decay
    ! ε = (c/(σ-1)*(po+1)^(1-σ) + 2upo²/(2*po+1))^0.5 for algebraic decay

    ! Error due to truncation
    select case(nodes)
      case('L')
        ! 2*px = 2M - 2
        p_fit = 2*px
      case('RR')
        ! 2*px = 2M - 1
        p_fit = 2*px + 1
      case default
        p_fit = px+1 
    end select

    select case(decay)
    ! exponential
    case(1)
      if (temporal) then
        err_est = c/sigma * exp(-sigma*(p_fit))
      else
        err_est = c/sigma * exp(-sigma*(px+1))
      end if
    ! algebraic
    case(2)
      if (sigma <= 1) then
        err_est = sqrt( 2*u_le_filt(size(u_le_filt))**2 / &
                    ( 2*indices(size(indices))+1)       )
        return
      end if
      if (temporal) then
        err_est = c/(sigma-1) * (p_fit)**(1-sigma)
      else
        err_est = c/(sigma-1) * (px+1)**(1-sigma)
      end if
    end select     

    ! Error due to quadrature
    if (quad) then
        err_est = err_est + 2*u_le(size(u_le))**2/(2*px+1)
    end if

    err_est = sqrt(err_est)

  end function Error_1D

end module

