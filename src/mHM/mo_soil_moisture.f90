!> \file mo_soil_moisture.f90
!> \copydoc mo_soil_moisture

!> \brief Soil moisture of the different layers
!> \details Soil moisture in the different layers is calculated with
!! infiltration as \f$ (\theta / \theta_{sat})^\beta \f$
!! Then evapotranspiration is calculated from PET with a soil water stress  factor \f$ f_{SM} \f$
!! either using  the Feddes equation - processCase(3) = 1:
!! \f[ f_{SM} = \frac{\theta - \theta_\mathit{pwp}}{\theta_\mathit{fc} - \theta_\mathit{pwp}} \f]
!! or using the Jarvis equation - processCase(3) = 2:
!! \f[ f_{SM} = \frac{1}{\theta_\mathit{stress-index-C1}}
!! \frac{\theta - \theta_\mathit{pwp}}{\theta_\mathit{sat} - \theta_\mathit{pwp}} \f]
!> \authors Matthias Cuntz, Luis Samaniego
!> \date Dec 2012
!> \version 0.1
!> \changelog
!! - 2026: component ownership, explicit interfaces, and retained-kernel documentation cleanup.
!! - 2027: packed Feddes and Jarvis updates with running AET sum and zero-inflow shortcut.
!> \copyright Copyright 2005-\today, the mHM Developers, Luis Samaniego, Sabine Attinger: All rights reserved.
!! mHM is released under the LGPLv3+ license \license_note
!> \ingroup f_mhm
MODULE mo_soil_moisture

  USE mo_kind, ONLY : i4, dp

  IMPLICIT NONE
  PRIVATE

  PUBLIC :: feddes_et_reduction
  PUBLIC :: jarvis_et_reduction

  PUBLIC :: soil_moisture_direct_runoff
  PUBLIC :: soil_moisture_pervious
  PUBLIC :: soil_moisture  ! Soil moisture in different soil horizons

  ! ------------------------------------------------------------------

  interface soil_moisture_pervious
    module procedure soil_moisture_cell, soil_moisture_packed
  end interface

CONTAINS

  ! ------------------------------------------------------------------

  !    NAME
  !        soil_moisture

  !    PURPOSE
  !>       \brief Soil moisture in different soil horizons

  !>       \details Infiltration \f$I\f$ from one layer \f$k-1\f$ to the next \f$k\f$ on
  !>       pervious areas is calculated as (omit \f$t\f$)
  !>       \f[ I[k] = I[k-1] (\theta[k] / \theta_{sat}[k])^{\beta[k]} \f]
  !>       Then soil moisture can be calculated as (omit \f$k\f$)
  !>       \f[ \theta[t] = \theta[t-1] + I[t] - \mathit{ET}[t] \f]
  !>       with \f$ \mathit{ET} \f$ (omit \f$[k,t]\f$) being
  !>       \f[ \mathit{ET} = f_\mathrm{roots} \cdot f_{SM} \cdot \mathit{PET} \f].

  !    HISTORY
  !>       \authors Matthias Cuntz

  !>       \date Dec 2012

  ! Modifications:
  ! Robert Schweppe Jun 2018 - refactoring and reformatting
  ! M. Cuneyd Demirel, Simon Stisen Jun 2020 - added Feddes and FC dependency on root fraction coefficient processCase(3) = 4

  recursive subroutine soil_moisture(processCase, frac_sealed, water_thresh_sealed, pet, evap_coeff, soil_moist_sat, frac_roots, &
                          soil_moist_FC, wilting_point, soil_moist_exponen, jarvis_thresh_c1, aet_canopy, prec_effec, &
                          runoff_sealed, storage_sealed, infiltration, soil_moist, aet, aet_sealed)

    implicit none
    integer(i4), intent(in) :: processCase !< 1 Feddes, 2 Jarvis, 3 Jarvis with root-dependent FC, 4 Feddes with root-dependent FC.
    real(dp), intent(in) :: frac_sealed !< Fraction of sealed area
    real(dp), intent(in) :: water_thresh_sealed !< Threshhold water depth in impervious areas [mm TS-1]
    real(dp), intent(in) :: pet !< Potential evapotranspiration for this interval [mm].
    real(dp), intent(in) :: evap_coeff !< Evaporation coefficent for free-water surface of that current month
    real(dp), dimension(:), intent(in) :: soil_moist_sat !< Horizon saturation capacity [mm].
    real(dp), dimension(:), intent(in) :: frac_roots !< Horizon fractions of roots.
    real(dp), dimension(:), intent(in) :: soil_moist_FC !< Horizon field capacity [mm].
    real(dp), dimension(:), intent(in) :: wilting_point !< Horizon permanent wilting point [mm].
    real(dp), dimension(:), intent(in) :: soil_moist_exponen !< Horizon infiltration exponent.
    real(dp), intent(in) :: jarvis_thresh_c1 !< Jarvis water-stress threshold.
    real(dp), intent(in) :: aet_canopy !< Canopy evapotranspiration for this interval [mm].
    real(dp), intent(in) :: prec_effec !< Effective precipitation for this interval [mm].
    real(dp), intent(inout) :: runoff_sealed !< Direct runoff from impervious areas
    real(dp), intent(inout) :: storage_sealed !< Retention storage of impervious areas
    real(dp), dimension(:), intent(inout) :: infiltration !< Horizon infiltration for this interval [mm].
    real(dp), dimension(:), intent(inout) :: soil_moist !< Horizon soil water storage [mm].
    real(dp), dimension(:), intent(out) :: aet !< Actual evapotranspiration for this interval [mm].
    real(dp), intent(out) :: aet_sealed !< actual ET from free-water surfaces,i.e impervious cover [mm TS-1]

    call soil_moisture_direct_runoff(frac_sealed, water_thresh_sealed, pet, evap_coeff, aet_canopy, prec_effec, &
      runoff_sealed, storage_sealed, aet_sealed)
    call soil_moisture_pervious(processCase, pet, soil_moist_sat, frac_roots, soil_moist_FC, wilting_point, &
      soil_moist_exponen, jarvis_thresh_c1, aet_canopy, prec_effec, infiltration, soil_moist, aet)
  end subroutine soil_moisture

  !> \brief Update sealed-area storage, runoff, and evaporation.
  recursive subroutine soil_moisture_direct_runoff(frac_sealed, water_thresh_sealed, pet, evap_coeff, aet_canopy, prec_effec, &
                                        runoff_sealed, storage_sealed, aet_sealed)

    use mo_constants, only : eps_dp

    implicit none
    real(dp), intent(in) :: frac_sealed !< Fraction of impervious area.
    real(dp), intent(in) :: water_thresh_sealed !< Impervious-area retention capacity [mm].
    real(dp), intent(in) :: pet !< Potential evapotranspiration for this interval [mm].
    real(dp), intent(in) :: evap_coeff !< Monthly evaporation coefficient for free-water surfaces.
    real(dp), intent(in) :: aet_canopy !< Canopy evapotranspiration for this interval [mm].
    real(dp), intent(in) :: prec_effec !< Effective precipitation for this interval [mm].
    real(dp), intent(inout) :: runoff_sealed !< Direct runoff from impervious areas [mm per interval].
    real(dp), intent(inout) :: storage_sealed !< Retention storage of impervious areas [mm].
    real(dp), intent(out) :: aet_sealed !< Actual evaporation from impervious areas [mm per interval].

    real(dp) :: tmp

    ! ----------------------------------------------------------------
    ! IMPERVIOUS COVER PROCESS
    ! ----------------------------------------------------------------
    runoff_sealed = 0.0_dp
    aet_sealed = 0.0_dp

    if (frac_sealed > 0.0_dp) then
      tmp = storage_sealed + prec_effec

      if (tmp > water_thresh_sealed) then
        runoff_sealed = tmp - water_thresh_sealed
        storage_sealed = water_thresh_sealed
      else
        runoff_sealed = 0.0_dp
        storage_sealed = tmp
      end if

      ! aET from sealed area is propotional to the available water content
      if (water_thresh_sealed > eps_dp) then
        aet_sealed = (pet / evap_coeff - aet_canopy) * (storage_sealed / water_thresh_sealed)
        ! numerical problem
        if (aet_sealed < 0.0_dp) aet_sealed = 0.0_dp
      else
        aet_sealed = huge(1.0_dp)
      end if

      ! sealed storage updata
      if (storage_sealed > aet_sealed) then
        storage_sealed = storage_sealed - aet_sealed
      else
        aet_sealed = storage_sealed
        storage_sealed = 0.0_dp
      end if
    end if
  end subroutine soil_moisture_direct_runoff

  !> \brief Select the stress response once for all horizons and cells.
  pure logical function uses_jarvis(processCase)
    integer(i4), intent(in) :: processCase !< Soil moisture process selection.
    select case (processCase)
    case (1, 4)
      uses_jarvis = .false.
    case (2, 3)
      uses_jarvis = .true.
    case default
      error stop "Unsupported soil moisture process case"
    end select
  end function uses_jarvis

  !> \brief Single-cell interface for callers with strided horizon slices.
  recursive subroutine soil_moisture_cell(processCase, pet, soil_moist_sat, frac_roots, soil_moist_FC, wilting_point, &
                                   soil_moist_exponen, jarvis_thresh_c1, aet_canopy, prec_effec, infiltration, &
                                   soil_moist, aet)

    implicit none
    integer(i4), intent(in) :: processCase !< 1 Feddes, 2 Jarvis, 3 Jarvis with root-dependent FC, 4 Feddes with root-dependent FC.
    real(dp), intent(in) :: pet !< Potential evapotranspiration for this interval [mm].
    real(dp), dimension(:), intent(in) :: soil_moist_sat !< Horizon saturation capacity [mm].
    real(dp), dimension(:), intent(in) :: frac_roots !< Horizon fractions of roots.
    real(dp), dimension(:), intent(in) :: soil_moist_FC !< Horizon field capacity [mm].
    real(dp), dimension(:), intent(in) :: wilting_point !< Horizon permanent wilting point [mm].
    real(dp), dimension(:), intent(in) :: soil_moist_exponen !< Horizon infiltration exponent.
    real(dp), intent(in) :: jarvis_thresh_c1 !< Jarvis water-stress threshold.
    real(dp), intent(in) :: aet_canopy !< Canopy evapotranspiration for this interval [mm].
    real(dp), intent(in) :: prec_effec !< Effective precipitation for this interval [mm].
    real(dp), dimension(:), intent(inout) :: infiltration !< Horizon infiltration for this interval [mm].
    real(dp), dimension(:), intent(inout) :: soil_moist !< Horizon soil water storage [mm].
    real(dp), dimension(:), intent(out) :: aet !< Actual evapotranspiration for this interval [mm].

    integer(i4) :: hh
    real(dp) :: inflow, aet_sum
    logical :: jarvis

    jarvis = uses_jarvis(processCase)
    inflow = prec_effec
    aet_sum = 0.0_dp
    do hh = 1, size(soil_moist_sat)
      call update_soil_layer(jarvis, inflow, pet - aet_canopy, soil_moist_sat(hh), frac_roots(hh), &
        soil_moist_FC(hh), wilting_point(hh), soil_moist_exponen(hh), jarvis_thresh_c1, &
        infiltration(hh), soil_moist(hh), aet(hh), aet_sum)
      inflow = infiltration(hh)
    end do
  end subroutine soil_moisture_cell

  !> \brief Update packed cells in horizon order for all pervious-soil process cases.
  !! All threads participate. The barrier after each horizon makes its infiltration and
  !! cumulative positive AET available to the next horizon.
  recursive subroutine soil_moisture_packed(processCase, pet, soil_moist_sat, frac_roots, soil_moist_FC, wilting_point, &
                                   soil_moist_exponen, aet_canopy, prec_effec, infiltration, soil_moist, &
                                   aet, aet_sum, jarvis_thresh_c1)

    implicit none
    integer(i4), intent(in) :: processCase !< Feddes (1, 4) or Jarvis (2, 3).
    real(dp), dimension(:), intent(in) :: pet !< Potential evapotranspiration for this interval [mm] per cell.
    real(dp), dimension(:, :), intent(in) :: soil_moist_sat !< Saturation capacity [mm] per cell and horizon.
    real(dp), dimension(:, :), intent(in) :: frac_roots !< Root fractions per cell and horizon.
    real(dp), dimension(:, :), intent(in) :: soil_moist_FC !< Field capacity [mm] per cell and horizon.
    real(dp), dimension(:, :), intent(in) :: wilting_point !< Permanent wilting point [mm] per cell and horizon.
    real(dp), dimension(:, :), intent(in) :: soil_moist_exponen !< Infiltration exponent per cell and horizon.
    real(dp), dimension(:), intent(in) :: aet_canopy !< Canopy evapotranspiration for this interval [mm] per cell.
    real(dp), dimension(:), intent(in) :: prec_effec !< Effective precipitation for this interval [mm] per cell.
    real(dp), dimension(:, :), intent(inout) :: infiltration !< Infiltration for this interval [mm] per cell and horizon.
    real(dp), dimension(:, :), intent(inout) :: soil_moist !< Soil water storage [mm] per cell and horizon.
    real(dp), dimension(:, :), intent(inout) :: aet !< Actual evapotranspiration for this interval [mm] per cell and horizon.
    real(dp), dimension(:), intent(inout) :: aet_sum !< Scratch: running sum of positive upper-horizon AET [mm] per cell.
    real(dp), optional, intent(in) :: jarvis_thresh_c1(:) !< Per-cell stress threshold for Jarvis only.
    integer(i4) :: k, hh
    real(dp) :: inflow, threshold, total
    logical :: jarvis

    jarvis = uses_jarvis(processCase)
    if (jarvis .and. .not. present(jarvis_thresh_c1)) error stop "Missing Jarvis soil moisture threshold"
    threshold = 0.0_dp
    do hh = 1, size(soil_moist_sat, 2)
      !$omp do schedule(static)
      do k = 1, size(soil_moist_sat, 1)
        if (hh == 1) then
          inflow = prec_effec(k)
          total = 0.0_dp
        else
          inflow = infiltration(k, hh - 1)
          total = aet_sum(k)
        end if
        if (jarvis) threshold = jarvis_thresh_c1(k)
        call update_soil_layer(jarvis, inflow, pet(k) - aet_canopy(k), soil_moist_sat(k, hh), frac_roots(k, hh), &
          soil_moist_FC(k, hh), wilting_point(k, hh), soil_moist_exponen(k, hh), threshold, &
          infiltration(k, hh), soil_moist(k, hh), aet(k, hh), total)
        aet_sum(k) = total
      end do
      !$omp end do
    end do
  end subroutine soil_moisture_packed

  !> \brief Apply the pervious water balance to one cell and horizon.
  pure subroutine update_soil_layer(jarvis, inflow, demand, saturation, roots, field_capacity, wilting_point, &
                                   exponent, threshold, infiltration, moisture, aet, aet_sum)
    use mo_constants, only: eps_dp
    implicit none
    logical, intent(in) :: jarvis !< Use Jarvis stress for cases 2 and 3.
    real(dp), intent(in) :: inflow !< Effective precipitation or infiltration from the layer above [mm].
    real(dp), intent(in) :: demand !< Potential ET remaining after canopy evaporation [mm].
    real(dp), intent(in) :: saturation !< Saturation capacity [mm].
    real(dp), intent(in) :: roots !< Fraction of roots in this layer.
    real(dp), intent(in) :: field_capacity !< Field capacity [mm].
    real(dp), intent(in) :: wilting_point !< Permanent wilting point [mm].
    real(dp), intent(in) :: exponent !< Infiltration exponent.
    real(dp), intent(in) :: threshold !< Jarvis water-stress threshold.
    real(dp), intent(out) :: infiltration !< Water passed to the next layer [mm].
    real(dp), intent(inout) :: moisture !< Soil water storage [mm].
    real(dp), intent(out) :: aet !< Soil evapotranspiration [mm].
    real(dp), intent(inout) :: aet_sum !< Cumulative positive soil ET, top to bottom [mm].
    real(dp) :: fraction, retained, stress

    ! Zero inflow leaves storage unchanged before evapotranspiration.
    if (moisture > saturation) then
      infiltration = inflow
    else
      fraction = 0.0_dp
      if (moisture > eps_dp .and. inflow /= 0.0_dp) fraction = exp(exponent * log(moisture / saturation))
      retained = inflow * (1.0_dp - fraction)
      if (moisture + retained > saturation) then
        infiltration = inflow + (moisture - saturation)
        moisture = saturation
      else
        infiltration = inflow - retained
        moisture = moisture + retained
      end if
    end if

    if (jarvis) then
      stress = jarvis_et_reduction(moisture, saturation, wilting_point, roots, threshold)
    else
      stress = feddes_et_reduction(moisture, field_capacity, wilting_point, roots)
    end if
    aet = (demand - aet_sum) * stress
    if (aet < 0.0_dp) aet = 0.0_dp
    if (moisture > aet) then
      moisture = moisture - aet
    else
      aet = moisture - eps_dp
      moisture = eps_dp
    end if
    if (moisture < eps_dp) moisture = eps_dp
    if (aet > 0.0_dp) aet_sum = aet_sum + aet
  end subroutine update_soil_layer

  ! ------------------------------------------------------------------

  !    NAME
  !        feddes_et_reduction

  !    PURPOSE
  !>       \brief stress factor for reducing evapotranspiration based on actual soil moisture

  !>       \details Potential evapotranspiration is reduced to 0 if SM is lower PWP. PET is equal
  !>       fraction of roots if soil moisture is exceeding field capacity. If soil moisture is
  !>       in between PWP and FC PET is reduced by fraction of roots times a stress factor.

  !>       The ET reduction factor \f$ f \f$ is estimated as
  !>       \f[ f = \left\{
  !>       \begin{array}{lr}
  !>       f_{roots}  & if \theta \ge \theta_{fc}\\
  !>       f_{roots} \cdot \frac{\theta - \theta_\mathit{pwp}}{\theta_\mathit{fc} - \theta_\mathit{pwp}} &
  !>       if \theta < \theta_{fc} \\
  !>       0 & if \theta < \theta_{pwp}
  !>       \end{array}
  !>       \right. \f]

  !    RETURN
  !>       \return real(dp) :: feddes_et_reduction; et reduction factor

  !    HISTORY
  !>       \authors Matthias Cuntz, Cueneyd Demirel, Matthias Zink

  !>       \date March 2017

  ! Modifications:
  ! Robert Schweppe Jun 2018 - refactoring and reformatting
  ! M. Cuneyd Demirel, Simon Stisen Jun 2020 - added Feddes and FC dependency on root fraction coefficient processCase(3) = 4

  elemental pure FUNCTION feddes_et_reduction(soil_moist, soil_moist_FC, wilting_point, frac_roots)
    implicit none
    real(dp), intent(in) :: soil_moist !< Horizon soil water storage [mm].
    real(dp), intent(in) :: soil_moist_FC !< Horizon field capacity [mm].
    real(dp), intent(in) :: wilting_point !< Horizon permanent wilting point [mm].
    real(dp), intent(in) :: frac_roots !< Horizon fractions of roots.

    ! reference evapotranspiration in [mm s-1]
    real(dp) :: feddes_et_reduction

    !    SM >= FC
    if (soil_moist >= soil_moist_FC) then
      feddes_et_reduction = frac_roots
      ! PW < SM < FC
    else if (soil_moist > wilting_point) then
      feddes_et_reduction = frac_roots * (soil_moist - wilting_point) / (soil_moist_FC - wilting_point)
      ! SM <= PW
    else
      feddes_et_reduction = 0.0_dp
    end if

  END FUNCTION feddes_et_reduction

  ! ------------------------------------------------------------------

  !    NAME
  !        jarvis_et_reduction

  !    PURPOSE
  !>       \brief stress factor for reducing evapotranspiration based on actual soil moisture

  !>       \details The soil moisture stress factor is estimated based on the normalized soil water
  !>       content. The normalized soil water content \f$ \theta_{norm} \f$ is estimated as:
  !>       \f[ \theta_{norm} =  \frac{\theta - \theta_\mathit{pwp}}
  !>       {\theta_{sat} - \theta_{pwp}}  \f]
  !>       The ET reduction factor \f$ f \f$ is estimated as
  !>       \f[ f = \left\{
  !>       \begin{array}{lr}
  !>       f_{roots}  & if \theta_{norm} \ge jarvis\_sm\_threshold\_c1 \\
  !>       f_{roots}\frac{\theta_{norm}}{jarvis\_sm\_threshold\_c1}  &
  !>       if  \theta_{norm} < jarvis\_sm\_threshold\_c1 \\
  !>       \end{array}
  !>       \right. \f]

  !    RETURN
  !>       \return real(dp) :: jarvis_et_reduction; et reduction factor

  !    HISTORY
  !>       \authors Cueneyd Demirel, Matthias Zink

  !>       \date March 2017

  ! Modifications:
  ! Robert Schweppe Jun 2018 - refactoring and reformatting
  ! M. Cuneyd Demirel, Simon Stisen Jun 2020 - added Feddes and FC dependency on root fraction coefficient processCase(3) = 4

  elemental pure FUNCTION jarvis_et_reduction(soil_moist, soil_moist_sat, wilting_point, frac_roots, jarvis_thresh_c1)
    implicit none
    real(dp), intent(in) :: soil_moist !< Horizon soil water storage [mm].
    real(dp), intent(in) :: soil_moist_sat !< Horizon saturation capacity [mm].
    real(dp), intent(in) :: wilting_point !< Horizon permanent wilting point [mm].
    real(dp), intent(in) :: frac_roots !< Horizon fractions of roots.
    real(dp), intent(in) :: jarvis_thresh_c1 !< Jarvis water-stress threshold.

    ! reference evapotranspiration in [mm]
    real(dp) :: jarvis_et_reduction

    ! normalized soil water content
    real(dp) :: theta_inorm

    ! Calculating normalized Soil Water Content
    theta_inorm = (soil_moist - wilting_point) / (soil_moist_sat - wilting_point)

    ! correct for numerical unaccuracies
    if (theta_inorm .LT. 0.0_dp) theta_inorm = 0.0_dp
    if (theta_inorm .GT. 1.0_dp) theta_inorm = 1.0_dp

    ! estimate fraction of ET demand based on root fraction and SM status using theta_inorm
    ! theta_inorm >= jarvis_thresh_c1
    if (theta_inorm .GE. jarvis_thresh_c1) then
      jarvis_et_reduction = frac_roots
    else if (theta_inorm .LT. jarvis_thresh_c1) then
      jarvis_et_reduction = frac_roots * (theta_inorm / jarvis_thresh_c1)
    end if

  END FUNCTION jarvis_et_reduction

END MODULE mo_soil_moisture
