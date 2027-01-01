!> \file test_packed_feddes.f90
!> \brief Compare packed Feddes updates against the scalar water balance over successive steps.
!> \copyright Copyright 2005-\today, the mHM Developers, Luis Samaniego, Sabine Attinger: All rights reserved.
!! mHM is released under the LGPLv3+ license \license_note
program test_packed_feddes
  use mo_kind, only: i4, dp
  use mo_constants, only: eps_dp
  use mo_soil_moisture, only: soil_moisture_pervious, soil_moisture_pervious_feddes_packed
  implicit none
  integer(i4), parameter :: n = 17, max_layers = 6
  integer(i4) :: k, j, layers, step
  real(dp) :: pet(n), canopy(n), rain(n), scratch(n)
  real(dp) :: sat(n,max_layers), roots(n,max_layers), fc(n,max_layers), wp(n,max_layers), exponent(n,max_layers)
  real(dp) :: sm(n,max_layers), inf(n,max_layers), aet(n,max_layers)
  real(dp) :: ref_sm(n,max_layers), ref_inf(n,max_layers), ref_aet(n,max_layers)
  real(dp), parameter :: tol = 1.e-12_dp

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
    do step = 1, 4
      do k = 1, n
        pet(k) = real(mod(k, 7), dp)
        canopy(k) = 0.3_dp
        rain(k) = merge(0.0_dp, 15.0_dp*k, mod(k+step, 2) == 0)
        call soil_moisture_pervious(1_i4, pet(k), sat(k,:layers), roots(k,:layers), fc(k,:layers), wp(k,:layers), &
          exponent(k,:layers), 0.0_dp, canopy(k), rain(k), ref_inf(k,:layers), ref_sm(k,:layers), ref_aet(k,:layers))
      end do
      scratch = -999.0_dp
      !$omp parallel default(shared)
      call soil_moisture_pervious_feddes_packed(pet, sat(:,:layers), roots(:,:layers), fc(:,:layers), wp(:,:layers), &
        exponent(:,:layers), canopy, rain, inf(:,:layers), sm(:,:layers), aet(:,:layers), scratch)
      !$omp end parallel
      if (.not. all(abs(sm(:,:layers)-ref_sm(:,:layers)) <= tol)) error stop "Feddes storage differs"
      if (.not. all(abs(inf(:,:layers)-ref_inf(:,:layers)) <= tol)) error stop "Feddes infiltration differs"
      if (.not. all(abs(aet(:,:layers)-ref_aet(:,:layers)) <= tol)) error stop "Feddes AET differs"
    end do
  end do
end program test_packed_feddes
