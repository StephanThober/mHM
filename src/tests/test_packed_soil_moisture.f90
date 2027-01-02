!> \file test_packed_soil_moisture.f90
!> \brief Compare all packed soil process cases against the original scalar balance over successive steps.
!> \copyright Copyright 2005-\today, the mHM Developers, Luis Samaniego, Sabine Attinger: All rights reserved.
!! mHM is released under the LGPLv3+ license \license_note
program test_packed_soil_moisture
  use mo_kind, only: i4, dp
  use mo_constants, only: eps_dp
  use mo_soil_moisture, only: soil_moisture_pervious, feddes_et_reduction, jarvis_et_reduction
  implicit none
  integer(i4), parameter :: n = 17, max_layers = 6
  integer(i4) :: k, j, layers, step, soil_case
  real(dp) :: pet(n), canopy(n), rain(n), scratch(n)
  real(dp), target :: threshold(n)
  real(dp), pointer :: jarvis_threshold(:)
  real(dp) :: cell_sm(n,max_layers), cell_inf(n,max_layers), cell_aet(n,max_layers)
  real(dp) :: sat(n,max_layers), roots(n,max_layers), fc(n,max_layers), wp(n,max_layers), exponent(n,max_layers)
  real(dp) :: sm(n,max_layers), inf(n,max_layers), aet(n,max_layers)
  real(dp) :: ref_sm(n,max_layers), ref_inf(n,max_layers), ref_aet(n,max_layers)
  real(dp), parameter :: tol = 1.e-12_dp

  do soil_case = 1, 4
    nullify(jarvis_threshold)
    if (soil_case == 2 .or. soil_case == 3) jarvis_threshold => threshold
    do layers = 1, max_layers
      do j = 1, layers
        do k = 1, n
          sat(k,j) = real(40*j + k, dp)
          fc(k,j) = 0.7_dp * sat(k,j)
          wp(k,j) = 0.2_dp * sat(k,j)
          exponent(k,j) = 1.5_dp + 0.01_dp * k
          roots(k,j) = 1.0_dp / layers
          sm(k,j) = 0.1_dp * mod(k+j, 12) * sat(k,j)
        end do
        sm(1:5,j) = [eps_dp, wp(2,j), fc(3,j), sat(4,j), sat(5,j)+1.0_dp]
      end do
      ref_sm(:,:layers) = sm(:,:layers)
      cell_sm(:,:layers) = sm(:,:layers)
      do step = 1, 4
        do k = 1, n
          pet(k) = real(mod(k, 7), dp)
          canopy(k) = 0.3_dp
          rain(k) = merge(0.0_dp, 15.0_dp*k, mod(k+step, 2) == 0)
          threshold(k) = 0.3_dp + 0.02_dp*k
          call reference_balance(soil_case, pet(k), sat(k,:layers), roots(k,:layers), fc(k,:layers), wp(k,:layers), &
            exponent(k,:layers), threshold(k), canopy(k), rain(k), ref_inf(k,:layers), ref_sm(k,:layers), ref_aet(k,:layers))
          call soil_moisture_pervious(soil_case, pet(k), sat(k,:layers), roots(k,:layers), fc(k,:layers), wp(k,:layers), &
            exponent(k,:layers), threshold(k), canopy(k), rain(k), cell_inf(k,:layers), cell_sm(k,:layers), cell_aet(k,:layers))
        end do
        scratch = -999.0_dp
        !$omp parallel default(shared)
        call soil_moisture_pervious(soil_case, pet, sat(:,:layers), roots(:,:layers), fc(:,:layers), wp(:,:layers), &
          exponent(:,:layers), canopy, rain, inf(:,:layers), sm(:,:layers), aet(:,:layers), scratch, jarvis_threshold)
        !$omp end parallel
        if (.not. all(abs(cell_sm(:,:layers)-ref_sm(:,:layers)) <= tol)) error stop "Single-cell storage differs"
        if (.not. all(abs(cell_inf(:,:layers)-ref_inf(:,:layers)) <= tol)) error stop "Single-cell infiltration differs"
        if (.not. all(abs(cell_aet(:,:layers)-ref_aet(:,:layers)) <= tol)) error stop "Single-cell AET differs"
        if (.not. all(abs(sm(:,:layers)-ref_sm(:,:layers)) <= tol)) error stop "Soil storage differs"
        if (.not. all(abs(inf(:,:layers)-ref_inf(:,:layers)) <= tol)) error stop "Soil infiltration differs"
        if (.not. all(abs(aet(:,:layers)-ref_aet(:,:layers)) <= tol)) error stop "Soil AET differs"
      end do
    end do
  end do

contains

  !> \brief Pre-optimization balance, including the masked sum and power law on dry steps.
  subroutine reference_balance(process, potential, capacity, fractions, field, wilt, beta, limit, interception, &
                               precipitation, drainage, storage, actual)
    integer(i4), intent(in) :: process !< Soil moisture process case.
    real(dp), intent(in) :: potential !< Potential ET [mm].
    real(dp), intent(in) :: capacity(:) !< Saturation capacity [mm].
    real(dp), intent(in) :: fractions(:) !< Root fractions.
    real(dp), intent(in) :: field(:) !< Field capacity [mm].
    real(dp), intent(in) :: wilt(:) !< Wilting point [mm].
    real(dp), intent(in) :: beta(:) !< Infiltration exponents.
    real(dp), intent(in) :: limit !< Jarvis threshold.
    real(dp), intent(in) :: interception !< Canopy ET [mm].
    real(dp), intent(in) :: precipitation !< Effective precipitation [mm].
    real(dp), intent(out) :: drainage(:) !< Infiltration [mm].
    real(dp), intent(inout) :: storage(:) !< Soil water [mm].
    real(dp), intent(out) :: actual(:) !< Actual soil ET [mm].
    integer(i4) :: h
    real(dp) :: water, fraction, increment, stress

    water = precipitation
    do h = 1, size(storage)
      if (storage(h) > capacity(h)) then
        drainage(h) = water
      else
        fraction = 0.0_dp
        if (storage(h) > eps_dp) fraction = exp(beta(h)*log(storage(h)/capacity(h)))
        increment = water*(1.0_dp-fraction)
        if (storage(h)+increment > capacity(h)) then
          drainage(h) = water + (storage(h)-capacity(h))
          storage(h) = capacity(h)
        else
          drainage(h) = water-increment
          storage(h) = storage(h)+increment
        end if
      end if
      water = drainage(h)
      actual(h) = potential-interception
      if (h > 1) actual(h) = actual(h)-sum(actual(:h-1), mask=actual(:h-1)>0.0_dp)
      if (process == 1 .or. process == 4) then
        stress = feddes_et_reduction(storage(h),field(h),wilt(h),fractions(h))
      else
        stress = jarvis_et_reduction(storage(h),capacity(h),wilt(h),fractions(h),limit)
      end if
      actual(h) = max(0.0_dp,actual(h)*stress)
      if (storage(h) > actual(h)) then
        storage(h) = storage(h)-actual(h)
      else
        actual(h) = storage(h)-eps_dp
        storage(h) = eps_dp
      end if
      storage(h) = max(storage(h),eps_dp)
    end do
  end subroutine reference_balance
end program test_packed_soil_moisture
