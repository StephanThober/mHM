!> \file test_mpr_feigl2026.f90
!> \brief Regression of the Feigl et al. (2026) transfer functions against independent reference values.
!> \details Reference values were evaluated in Python (math module) directly from the published
!! equations (1), (2), (E3), (E4) and (E5), including the MPR 1.0 bounds of the original setup.
!> \date Dec 2026
!> \copyright Copyright 2005-\today, the mHM Developers, Luis Samaniego, Sabine Attinger: All rights reserved.
!! mHM is released under the LGPLv3+ license \license_note
program test_mpr_feigl2026
  use mo_kind, only: dp
  use mo_mpr_feigl2026, only: feigl_ksat, feigl_theta_s, feigl_field_capacity, feigl_froots_forest, &
    feigl_froots_pervious, feigl_max_interception, feigl_slope_degree, feigl_theta_s_min, feigl_theta_s_max
  implicit none

  call check(feigl_ksat(1.45_dp, 3.2_dp, 9.5_dp, 350.0_dp, 40.0_dp), 60.64140636072028_dp, 'ksat temperate')
  call check(feigl_ksat(1.30_dp, 0.5_dp, -2.0_dp, 1200.0_dp, 15.0_dp), 4.043834374936016_dp, 'ksat cold')
  ! Case 1 (sand < 66.5 %) and case 2 values below the lower MPR bound are clipped to 0.01.
  call check(feigl_theta_s(40.0_dp, 350.0_dp, 1.4_dp), feigl_theta_s_min, 'theta_s case 1 bound')
  call check(feigl_theta_s(80.0_dp, 350.0_dp, 1.5_dp), feigl_theta_s_min, 'theta_s case 2 bound')
  call check(feigl_theta_s(70.0_dp, 7.0_dp, 1.2_dp), feigl_theta_s_min, 'theta_s negative case 2')
  ! ln(1) = 0 makes case 1 infinite; the published bound limits it to 1.
  call check(feigl_theta_s(1.0_dp, 350.0_dp, 1.4_dp), feigl_theta_s_max, 'theta_s sand=1 limit')
  call check(feigl_field_capacity(25.0_dp, 3.0_dp, 17.0_dp), 0.00039968038348871487_dp, 'field capacity clay')
  call check(feigl_field_capacity(5.0_dp, 20.0_dp, 0.5_dp), 0.0019611613513818398_dp, 'field capacity sand')
  call check(feigl_froots_forest(40.0_dp, 1.4_dp, 9.0_dp), 0.036888794541139365_dp, 'forest roots overflow limit')
  call check(feigl_froots_forest(1.0_dp, 0.5_dp, 9.0_dp), 0.0_dp, 'forest roots ln(1)')
  call check(feigl_froots_pervious(2.0_dp, 350.0_dp), 0.0038959029770282263_dp, 'pervious roots')
  call check(feigl_froots_pervious(0.0_dp, 350.0_dp), 0.0_dp, 'pervious roots flat')
  call check(feigl_max_interception(1.0e-10_dp), 8.58762871593257e-11_dp, 'interception lower LAI bound')
  call check(feigl_max_interception(3.0_dp), 2.9383116693077937_dp, 'interception LAI 3')
  call check(feigl_slope_degree(10.0_dp), 5.710593137499643_dp, 'slope percent to degree')
  write(*, '(a)') 'test_mpr_feigl2026: all checks passed'

contains

  subroutine check(actual, expected, label)
    real(dp), intent(in) :: actual !< Value returned by the kernel.
    real(dp), intent(in) :: expected !< Independent reference value.
    character(*), intent(in) :: label !< Check description.
    if (abs(actual - expected) > 1.0e-12_dp * max(1.0_dp, abs(expected))) then
      write(*, '(a, 2es24.16)') 'FAILED ' // label, actual, expected
      error stop 1
    end if
  end subroutine check

end program test_mpr_feigl2026
