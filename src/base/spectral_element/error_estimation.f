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

!> summary:  Error estimator for one-dimensional spectral approximations
!> author:   Matti Schulze, Erik Pfister
!> date:     2024/11/19
!>
!> Evaluates an estimate of the L2 error from the decay of the Legendre
!> coefficients.
!> Spatial estimates refer to [-1,1]. Metric factors are applied by the caller.
!> Temporal estimates use a modified tail for the endpoint order of the nodes.
!===============================================================================

module Error_Estimator
  use Kind_Parameters, only: RNP
  use, intrinsic :: ieee_arithmetic

  implicit none
  private
  public :: Error_1D ! Reuse the existing modal fit in the 3D estimator.
  public :: EstimateSpatialError_1D
  public :: EstimateTemporalError_1D

contains

  !-----------------------------------------------------------------------------
  !> Estimates the spatial L2 error from nodal values

  function EstimateSpatialError_1D(u, N, decay, quad, VL_inv, &
                                   fit_amplitudes) result(err_est)
    real(RNP),         intent(in) :: u(:)           !< nodal values
    integer,           intent(in) :: N              !< fitted tail modes
    integer,           intent(in) :: decay          !< decay model
      !! 1: exponential, 2: algebraic.
    logical,           intent(in) :: quad           !< include quadrature
    real(RNP),         intent(in) :: VL_inv(:,:)    !< inverse modal VDM
    logical, optional, intent(in) :: fit_amplitudes !< fit amplitudes [F]
      !! For exponential decay only. Otherwise fit weighted squares.
    real(RNP)                     :: err_est        !< estimated L2 error

    err_est = EstimateError_1D(u, N, decay, quad, .false., '  ', VL_inv, &
                                fit_amplitudes)

  end function EstimateSpatialError_1D

  !-----------------------------------------------------------------------------
  !> Estimates the temporal L2 error from nodal values
  !>
  !> For Radau-right fits, omit the initial value.

  function EstimateTemporalError_1D(u, N, decay, nodes, VL_inv, &
                                    fit_amplitudes) result(err_est)
    real(RNP),         intent(in) :: u(:)           !< nodal values
    integer,           intent(in) :: N              !< fitted tail modes
    integer,           intent(in) :: decay          !< decay model
      !! 1: exponential, 2: algebraic.
    character(len=*),  intent(in) :: nodes          !< collocation nodes
      !! 'L': Lobatto, 'RR': Radau-right.
    real(RNP),         intent(in) :: VL_inv(:,:)    !< inverse modal VDM
    logical, optional, intent(in) :: fit_amplitudes !< fit amplitudes [F]
      !! For exponential decay only. Otherwise fit weighted squares.
    real(RNP)                     :: err_est        !< estimated L2 error

    err_est = EstimateError_1D(u, N, decay, .false., .true., nodes, VL_inv, &
                                fit_amplitudes)

  end function EstimateTemporalError_1D

  !-----------------------------------------------------------------------------
  !> Estimates the L2 error from nodal values
  !>
  !> Values and inverse Legendre VDM must use the same node ordering.
  !> For temporal Radau-right fits, omit the initial value.

  function EstimateError_1D(u, N, decay, quad, temporal, nodes, VL_inv, &
                            fit_amplitudes) result(err_est)
    real(RNP),         intent(in) :: u(:)           !< nodal values
    integer,           intent(in) :: N              !< fitted tail modes
    integer,           intent(in) :: decay          !< decay model
      !! 1: exponential, 2: algebraic.
    logical,           intent(in) :: quad           !< include quadrature
    logical,           intent(in) :: temporal       !< use temporal order
    character(len=*),  intent(in) :: nodes          !< collocation nodes
      !! 'L': Lobatto, 'RR': Radau-right.
    real(RNP),         intent(in) :: VL_inv(:,:)    !< inverse modal VDM
    logical, optional, intent(in) :: fit_amplitudes !< fit amplitudes [F]
      !! For exponential decay only. Otherwise fit weighted squares.
    real(RNP)                     :: err_est        !< estimated L2 error

    integer :: px

    px = size(u) - 1

    ! Legendre coefficients u_le = VL_inv * u
    err_est = Error_1D( matmul(VL_inv, u), px, decay             &
                      , N, quad, temporal, nodes, fit_amplitudes )

  end function EstimateError_1D

  !-----------------------------------------------------------------------------
  !> Estimates the L2 error from Legendre coefficients
  !>
  !> The first entry contains the coefficient of degree zero.

  function Error_1D( &
      u_le, px, decay, N, quad, temporal, nodes, fit_amplitudes) result(err_est)
    real(RNP),         intent(in) :: u_le(:)        !< Legendre modes 0:px
    integer,           intent(in) :: px             !< polynomial degree
    integer,           intent(in) :: decay          !< decay model
      !! 1: exponential, 2: algebraic.
    integer,           intent(in) :: N              !< fitted tail modes
    logical,           intent(in) :: quad           !< include quadrature
    logical,           intent(in) :: temporal       !< use temporal order
    character(len=*),  intent(in) :: nodes          !< collocation nodes
      !! 'L': Lobatto, 'RR': Radau-right.
    logical, optional, intent(in) :: fit_amplitudes !< fit amplitudes [F]
      !! For exponential decay only. Otherwise fit weighted squares.
    real(RNP)                     :: err_est        !< estimated L2 error

    real(RNP), allocatable :: u_le_filt(:)
    integer,   allocatable :: indices(:)
    logical,   allocatable :: mask(:)
    real(RNP) :: c, sigma
    real(RNP) :: sum_x, sum_y, sum_xx, sum_xy
    real(RNP) :: x(N), y(N)
    integer   :: i, p_fit
    logical   :: amplitude_fit
    real(RNP) :: a

    !---------------------------------------------------------------------------
    ! filter

    ! The filter below requires at least two coefficients.
    err_est = 0
    if (size(u_le) == 0) return
    if (size(u_le) == 1) then
      err_est = sqrt(2.0_RNP) * abs(u_le(1))
      return
    end if

    allocate(mask(size(u_le)))

    ! Suppress symmetry-induced small modes before the logarithmic fit.
    ! An absolute cutoff could discard the tail of exactly represented fields.

    ! Filter if the right coefficient is larger (alternating),
    ! except for the last coefficient.
    ! 1E6: check if the last coefficient is significantly smaller
    ! than the one to the left.

    mask(size(u_le)) = &
        abs(u_le(size(u_le))) * 1E6 >= abs(u_le(size(u_le)-1))
    do i = size(u_le) - 1, 1, -1
      ! 1E2 allows a small tolerance for oscillation.
      mask(i) = abs(u_le(i)) * 1E2 > abs(u_le(i+1))
    end do

    ! Keep unscaled magnitudes and original modal indices.
    u_le_filt = pack(abs(u_le), mask)
    indices = pack([(i, i = 0, size(u_le) - 1)], mask)

    ! Preserve the existing Henderson / Willyard fallback for unusable fits.
    ! Use the L2 contribution of the last retained mode.
    if (size(u_le_filt) == 0) return
    err_est = sqrt( 2 * u_le_filt(size(u_le_filt))**2 &
                  / (2 * indices(size(indices)) + 1)   )
    if (size(u_le_filt) < N .or. N < 2) return
    ! Do not take logarithms of zero coefficients.
    if (any(u_le_filt(size(u_le_filt)-N+1:size(u_le_filt)) == 0)) return

    !---------------------------------------------------------------------------
    ! least-squares fit

    ! Fit the last N retained modes, which need not be consecutive.
    amplitude_fit = .false.
    if (present(fit_amplitudes)) amplitude_fit = fit_amplitudes .and. decay == 1

    select case(decay)
    ! exponential
    case(1)
      x = real(indices(size(indices)-N+1:size(indices)), RNP)
    ! algebraic
    case(2)
      ! Mode zero is outside the domain of the algebraic fit.
      if (any(indices(size(indices)-N+1:size(indices)) == 0)) return
      x = log(real(indices(size(indices)-N+1:size(indices)), RNP))
    case default
      return
    end select

    if (amplitude_fit) then
      y = log(u_le_filt(size(u_le_filt)-N+1:size(u_le_filt)))
    else
      ! 2û²/(2i+1) ≈ c * exp(-σ * i)
      y = log(2 * u_le_filt(size(u_le_filt)-N+1:size(u_le_filt))**2 &
        / (2 * real(indices(size(indices)-N+1:size(indices)), RNP) + 1)   )
    end if

    sum_x  = sum(x)
    sum_y  = sum(y)
    sum_xx = sum(x**2)
    sum_xy = sum(x*y)

    ! y = mx + n
    ! Fit for m=-σ and n=ln(c) and transform back
    if (N*sum_xx - sum_x**2 == 0) return
    sigma = (N*sum_xy - sum_x*sum_y) / (N*sum_xx - sum_x**2)
    c     = exp((sum_y - sigma * sum_x) / N)
    sigma = abs(sigma)
    if (.not. ieee_is_finite(sigma) .or. .not. ieee_is_finite(c)) then
      err_est = sqrt( 2 * u_le_filt(size(u_le_filt))**2 &
                    / (2 * indices(size(indices)) + 1)   )
      return
    end if

    ! These fitted tails are undefined or divergent; use the existing fallback.
    if (sigma == 0) return
    if (decay == 2 .and. sigma <= 1) return

    !---------------------------------------------------------------------------
    ! final calculation

    ! 2û²/(2i+1) ≈ c * exp(-σ * i)
    ! ε = (c/σ * exp(-σ*(po+1)) + 2upo²/(2*po+1))^0.5 for exponential decay
    ! ε = (c/(σ-1)*(po+1)^(1-σ) + 2upo²/(2*po+1))^0.5 for algebraic decay

    ! M = px + 1 is the number of collocation points.
    ! Error due to truncation
    select case(nodes)
    case('L')
      ! 2*px = 2M - 2
      p_fit = 2*px
    case('RR')
      ! 2*px + 1 = 2M - 1
      p_fit = 2*px + 1
    case default
      p_fit = px + 1
    end select

    select case(decay)
    ! exponential
    case(1)
      if (amplitude_fit) then
        a = real(px + 1, RNP)
        if (temporal) a = real(p_fit, RNP)
        ! Integral_a^infinity 2*c^2*exp(-2*sigma*s)/(2*s+1) ds.
        ! exp(x)*E1(x) avoids separately forming exp(sigma).
        err_est = 0
        if (c > 0) err_est = exp(2*log(c) - 2*sigma*a) &
                          * Scaled_E1(sigma*(2*a + 1))
      else if (temporal) then
        err_est = c/sigma * exp(-sigma*p_fit)
      else
        err_est = c/sigma * exp(-sigma*(px + 1))
      end if
    ! algebraic
    case(2)
      if (temporal) then
        err_est = c/(sigma - 1) * p_fit**(1 - sigma)
      else
        err_est = c/(sigma - 1) * (px + 1)**(1 - sigma)
      end if
    end select

    ! Error due to quadrature
    if (quad) then
      err_est = err_est + 2 * u_le(size(u_le))**2 / (2*px + 1)
    end if

    err_est = sqrt(err_est)

  end function Error_1D

  !-----------------------------------------------------------------------------
  !> Scaled exponential integral exp(x)*E1(x), for x > 0.
  !> Power series below one, continued fraction above; no upper tail cutoff.

  pure function Scaled_E1(x) result(value)
    real(RNP), intent(in) :: x
    real(RNP) :: value, term, series, b, c, d, delta
    integer :: k

    if (x < 1) then
      term = -x
      series = term
      do k = 2, 1000
        term = -term*x/k
        series = series + term/k
        if (abs(term/k) <= epsilon(x)*max(1.0_RNP, abs(series))) exit
      end do
      value = exp(x)*(-0.5772156649015328606_RNP - log(x) - series)
    else
      b = x + 1
      c = 1 / tiny(x)
      d = 1 / b
      value = d
      do k = 1, 1000
        b = b + 2
        d = 1 / (b - real(k,RNP)**2*d)
        c = b - real(k,RNP)**2/c
        delta = c*d
        value = value*delta
        if (abs(delta - 1) <= 4*epsilon(x)) exit
      end do
    end if

  end function Scaled_E1

end module Error_Estimator
