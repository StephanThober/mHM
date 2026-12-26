!> \file    mo_mpr_feigl2026.f90
!> \copydoc mo_mpr_feigl2026

!> \brief   Fixed AI-generated transfer functions of Feigl et al. (2026).
!> \details Optional MPR transfer-function set for saturated hydraulic conductivity,
!! saturated water content, field capacity, forest and pervious root fractions and
!! maximum canopy interception. The equations and all numeric coefficients are taken
!! verbatim from Feigl, Herrnegger and Schulz (2026), "Distilling hydrological and
!! land-surface model parameters from physio-geographical properties using
!! text-generating AI", Nature Water, doi:10.1038/s44221-026-00583-3, equations (1),
!! (2), (E3), (E4) and (E5) of the openly licensed (CC BY 4.0) Research Square version
!! doi:10.21203/rs.3.rs-7183457/v1. No coefficient was refitted.
!!
!! The original study applied these equations as string transfer functions in MPR 1.0
!! coupled to mHM 5.11 (GitHub MoritzFeigl/GenAI_for_HLSMs, Zenodo 17608038). The
!! surrounding regionalization chain is reproduced from the MPR 1.0 mHM configuration
!! (`predefined_nmls/mpr_mhm.nml`): conductivity is bounded below by 1.1 cm d-1 and
!! corrected by the mineral/effective bulk-density ratio in tillage horizons, saturated
!! water content is bounded to [0.01, 1], the permanent wilting point keeps the default
!! van Genuchten ratio applied to the new saturated water content, impervious root
!! fractions and the infiltration shape parameter keep their default transfer functions,
!! and level-1 fields use the default harmonic upscaling and root normalization.
!!
!! Limits of the published equations (for example exp() overflow or ln(1) = 0) are
!! evaluated explicitly with their IEEE limit values so that floating-point trapping
!! builds remain usable; no value is altered beyond these limits.
!> \version 0.1
!> \changelog
!! - 2026: implemented the Feigl et al. (2026) transfer-function set for the MPR container.
!> \authors Stephan Thober
!> \date    December 2026
!> \copyright Copyright 2005-\today, the mHM Developers, Luis Samaniego, Sabine Attinger: All rights reserved.
!! mHM is released under the LGPLv3+ license \license_note
!> \ingroup f_mpr
module mo_mpr_feigl2026

  use mo_kind, only: i4, dp
  use mo_constants, only: PI_dp
  use mo_mpr_constants, only: vGenuchten_sandtresh, inch_per_hour_to_centimetre_per_day
  use mo_grid_scaler, only: scaler_t, up_h_mean, up_max
  use mo_soil_database, only: soil_database_t
  use mo_mpr_smhorizons, only: mpr_constrain_soil_horizons

  implicit none

  private

  public :: feigl_ksat
  public :: feigl_theta_s
  public :: feigl_field_capacity
  public :: feigl_froots_forest
  public :: feigl_froots_pervious
  public :: feigl_max_interception
  public :: feigl_slope_degree
  public :: mpr_feigl_soil

  !> Lower conductivity bound of the MPR 1.0 mHM configuration [cm d-1].
  real(dp), public, parameter :: feigl_ks_min = 1.1_dp
  !> Saturated water-content bounds of the MPR 1.0 mHM configuration [-].
  real(dp), public, parameter :: feigl_theta_s_min = 0.01_dp
  real(dp), public, parameter :: feigl_theta_s_max = 1.0_dp
  !> Largest argument for which exp() is finite in double precision.
  real(dp), parameter :: max_exp_arg = 700.0_dp

contains

  !> \brief Saturated hydraulic conductivity, Feigl et al. (2026) equation (1).
  !> \details KSat = 70.69 (ln(bd) + lai/mat - 54.67 / (tan(elev) - elev - cos(sand) - 19.87)).
  !! The value replaces the default Cosby transfer function and therefore keeps its unit.
  elemental pure function feigl_ksat(bd, lai, mat, elev, sand) result(ks)
    real(dp), intent(in) :: bd !< Mineral soil bulk density [g cm-3].
    real(dp), intent(in) :: lai !< Mean leaf area index [-].
    real(dp), intent(in) :: mat !< Mean annual air temperature [degC], nonzero.
    real(dp), intent(in) :: elev !< Elevation [m]; tan() uses the value in radians as published.
    real(dp), intent(in) :: sand !< Sand content [%]; cos() uses the value in radians as published.
    real(dp) :: ks !< Unbounded conductivity [cm d-1].
    ks = 70.69_dp * (log(bd) + lai / mat - 54.67_dp / (tan(elev) - elev - cos(sand) - 19.87_dp))
  end function feigl_ksat

  !> \brief Saturated water content, Feigl et al. (2026) equation (E4), bounded to [0.01, 1].
  !> \details Case 1 (sand < 66.5 %): 40.71 / (42.95 ln(sand) 100).
  !! Case 2 (sand >= 66.5 %): atan(atan(dem) / (5.26 + tan(dem)/bd - sand/(dem + sin(bd) - 7.04))) / 100.
  !! The case threshold is the van Genuchten sand threshold used by the original MPR setup.
  elemental pure function feigl_theta_s(sand, dem, bd) result(theta_s)
    real(dp), intent(in) :: sand !< Sand content [%].
    real(dp), intent(in) :: dem !< Elevation [m].
    real(dp), intent(in) :: bd !< Bulk density [g cm-3]; effective in tillage horizons.
    real(dp) :: theta_s !< Bounded saturated water content [-].
    real(dp) :: denominator
    real(dp) :: ratio_denominator
    if (sand < vGenuchten_sandtresh) then
      denominator = 42.95_dp * log(sand) * 100.0_dp
      if (denominator > 0.0_dp) then
        theta_s = 40.71_dp / denominator
      else if (denominator < 0.0_dp) then
        theta_s = feigl_theta_s_min ! negative limit is bounded below
      else
        theta_s = feigl_theta_s_max ! +Inf for sand = 1 % is bounded above
      end if
    else
      ratio_denominator = 5.26_dp + tan(dem) / bd - sand / (dem + sin(bd) - 7.04_dp)
      if (abs(ratio_denominator) > 0.0_dp) then
        theta_s = atan(atan(dem) / ratio_denominator) / 100.0_dp
      else
        theta_s = sign(0.5_dp * PI_dp, atan(dem)) / 100.0_dp ! atan(+-Inf)
      end if
    end if
    theta_s = min(feigl_theta_s_max, max(feigl_theta_s_min, theta_s))
  end function feigl_theta_s

  !> \brief Field capacity, Feigl et al. (2026) equation (E3).
  !> \details FieldCap = |cos(atan(clay) - slope sin(1 / (mat_range (91.59 + clay)^19.54)))| / 100.
  elemental pure function feigl_field_capacity(clay, slope, mat_range) result(field_cap)
    real(dp), intent(in) :: clay !< Clay content [%].
    real(dp), intent(in) :: slope !< Terrain slope [degree].
    real(dp), intent(in) :: mat_range !< Mean annual air-temperature range [degC], positive.
    real(dp) :: field_cap !< Volumetric field capacity [-].
    field_cap = abs(cos(atan(clay) - slope * sin(1.0_dp / (mat_range * (91.59_dp + clay)**19.54_dp)))) / 100.0_dp
  end function feigl_field_capacity

  !> \brief Forest root-fraction weight, Feigl et al. (2026) equation (E5), forest case.
  !> \details log(sand) / (100 cos(1 / (exp((bd + sand)^31.59) cos(atan(tan(mat) / (9 + exp(mat))))))).
  !! For exp() arguments beyond double range the inner reciprocal is its IEEE limit zero.
  elemental pure function feigl_froots_forest(sand, bd, mat) result(f_roots)
    real(dp), intent(in) :: sand !< Horizon-mean sand content [%].
    real(dp), intent(in) :: bd !< Horizon-mean mineral bulk density [g cm-3].
    real(dp), intent(in) :: mat !< Mean annual air temperature [degC].
    real(dp) :: f_roots !< Unnormalized root-fraction weight [-].
    real(dp) :: exponent
    real(dp) :: inner
    exponent = (bd + sand)**31.59_dp
    if (exponent > max_exp_arg) then
      inner = 0.0_dp
    else
      inner = exp(-exponent) / cos(atan(tan(mat) / (9.0_dp + exp(mat))))
    end if
    f_roots = log(sand) / (100.0_dp * cos(inner))
  end function feigl_froots_forest

  !> \brief Pervious root-fraction weight, Feigl et al. (2026) equation (E5), pervious case.
  !> \details 26.44 (atan(slope) / (73.57 + atan(dem))) / 100.
  elemental pure function feigl_froots_pervious(slope, dem) result(f_roots)
    real(dp), intent(in) :: slope !< Terrain slope [degree].
    real(dp), intent(in) :: dem !< Elevation [m].
    real(dp) :: f_roots !< Unnormalized root-fraction weight [-].
    f_roots = 26.44_dp * (atan(slope) / (73.57_dp + atan(dem))) / 100.0_dp
  end function feigl_froots_pervious

  !> \brief Maximum canopy interception, Feigl et al. (2026) equation (2).
  !> \details -lai / (tan(ln(lai + 19.66)) - 1); finite and positive for the MPR LAI range [1e-10, 30].
  elemental pure function feigl_max_interception(lai) result(max_inter)
    real(dp), intent(in) :: lai !< Leaf area index [-].
    real(dp) :: max_inter !< Maximum canopy interception [mm].
    max_inter = -lai / (tan(log(lai + 19.66_dp)) - 1.0_dp)
  end function feigl_max_interception

  !> \brief Convert the mHM slope input [%] to the degree unit stated by Feigl et al. (2026).
  elemental pure function feigl_slope_degree(slope_percent) result(slope_degree)
    real(dp), intent(in) :: slope_percent !< Terrain slope [%].
    real(dp) :: slope_degree !< Terrain slope [degree].
    slope_degree = atan(slope_percent / 100.0_dp) * 180.0_dp / PI_dp
  end function feigl_slope_degree

  !> \brief Conductivity, saturated water content and field capacity of one soil horizon.
  elemental pure subroutine feigl_horizon(sand, clay, bd_mineral, bd_theta, till, lai, mat, mat_range, dem, slope, &
      theta_s, field_cap, ks)
    real(dp), intent(in) :: sand !< Sand content [%].
    real(dp), intent(in) :: clay !< Clay content [%].
    real(dp), intent(in) :: bd_mineral !< Mineral bulk density [g cm-3].
    real(dp), intent(in) :: bd_theta !< Effective (tillage) or mineral bulk density [g cm-3].
    logical, intent(in) :: till !< Whether the horizon is a tillage horizon.
    real(dp), intent(in) :: lai !< Mean leaf area index [-].
    real(dp), intent(in) :: mat !< Mean annual air temperature [degC].
    real(dp), intent(in) :: mat_range !< Mean annual air-temperature range [degC].
    real(dp), intent(in) :: dem !< Elevation [m].
    real(dp), intent(in) :: slope !< Terrain slope [degree].
    real(dp), intent(out) :: theta_s !< Saturated water content [-].
    real(dp), intent(out) :: field_cap !< Field capacity [-].
    real(dp), intent(out) :: ks !< Saturated hydraulic conductivity [cm d-1].
    ks = max(feigl_ks_min, feigl_ksat(bd_mineral, lai, mat, dem, sand))
    if (till) ks = ks * (bd_mineral / bd_theta)
    theta_s = feigl_theta_s(sand, dem, bd_theta)
    field_cap = feigl_field_capacity(clay, slope, mat_range)
  end subroutine feigl_horizon

  !> \brief Regionalize soil-moisture fields with the Feigl et al. (2026) transfer functions.
  !> \details Mirrors the default depth weighting and upscaling of `mpr_SMhorizons` and the
  !! soil-column variabilities of `mpr_sm`, but evaluates soil properties per level-0 cell
  !! because the new transfer functions depend on cell predictors. Bulk density for the
  !! infiltration exponent, wilting-point ratios and impervious root fractions come from
  !! the default kernels.
  subroutine mpr_feigl_soil(db, bd_till, pw_ratio_till, pw_ratio, pw_offset, root_coeff_impervious, infiltration_shape, &
      land_cover_l0, soil_id_l0, dem_l0, slope_l0, mat_l0, mat_range_l0, lai_l0, upscaler, &
      L1_beta, L1_SMs, L1_FC, L1_PW, L1_fRoots, KsVar_H0, KsVar_V0, SMs_FC0)
    type(soil_database_t), intent(in) :: db !< Domain soil database with horizon weights.
    real(dp), intent(in) :: bd_till(:, :, :) !< Land-cover-dependent tillage bulk density [g cm-3].
    real(dp), intent(in) :: pw_ratio_till(:, :, :) !< Default wilting-point/saturation ratio in tillage horizons.
    real(dp), intent(in) :: pw_ratio(:, :) !< Default wilting-point/saturation ratio below tillage.
    integer(i4), intent(in) :: pw_offset !< Horizon offset of `pw_ratio` in soil database mode 0.
    real(dp), intent(in) :: root_coeff_impervious !< Default impervious root-fraction coefficient.
    real(dp), intent(in) :: infiltration_shape !< Default infiltration shape factor.
    integer(i4), intent(in) :: land_cover_l0(:) !< Packed fine-cell land-cover classes.
    integer(i4), intent(in) :: soil_id_l0(:, :) !< Packed soil classes by input horizon.
    real(dp), intent(in) :: dem_l0(:) !< Packed elevation [m].
    real(dp), intent(in) :: slope_l0(:) !< Packed slope [degree].
    real(dp), intent(in) :: mat_l0(:) !< Packed mean annual air temperature [degC].
    real(dp), intent(in) :: mat_range_l0(:) !< Packed mean annual air-temperature range [degC].
    real(dp), intent(in) :: lai_l0(:) !< Packed temporal mean leaf area index [-].
    class(scaler_t), intent(inout) :: upscaler !< Connected fine-to-coarse grid mapping.
    real(dp), intent(out) :: L1_beta(:, :) !< Coarse-cell infiltration shape parameter.
    real(dp), intent(out) :: L1_SMs(:, :) !< Coarse-cell saturation storage [mm].
    real(dp), intent(out) :: L1_FC(:, :) !< Coarse-cell field capacity [mm].
    real(dp), intent(out) :: L1_PW(:, :) !< Coarse-cell permanent wilting point [mm].
    real(dp), intent(out) :: L1_fRoots(:, :) !< Normalized coarse-cell root fractions.
    real(dp), intent(out) :: KsVar_H0(:) !< Packed horizontal conductivity variability.
    real(dp), intent(out) :: KsVar_V0(:) !< Packed vertical conductivity variability.
    real(dp), intent(out) :: SMs_FC0(:) !< Packed saturation deficit relative to field capacity.
    integer(i4) :: k, h, j, s, l, n_cells, n_soil_horizons
    logical :: till
    real(dp) :: theta_s, field_cap, ks, w, bd_theta, sms_tot, dpth_f, dpth_t, thickness, sand_h, bd_h
    real(dp), allocatable :: beta0(:), sms0(:), fc0(:), pw0(:), froots0(:), has_zero0(:), has_zero1(:)

    n_cells = size(land_cover_l0)
    allocate(beta0(n_cells), sms0(n_cells), fc0(n_cells), pw0(n_cells), froots0(n_cells), has_zero0(n_cells))
    allocate(has_zero1(size(L1_fRoots, 1)))

    ! Soil-column variabilities summed over soil horizons, as in mpr_sm.
    !$omp parallel do default(shared) private(s, l, j, h, till, bd_theta, theta_s, field_cap, ks, sms_tot, n_soil_horizons) &
    !$omp schedule(static)
    do k = 1_i4, n_cells
      l = land_cover_l0(k)
      KsVar_H0(k) = 0.0_dp
      KsVar_V0(k) = 0.0_dp
      SMs_FC0(k) = 0.0_dp
      sms_tot = 0.0_dp
      if (db%mode == 0_i4) then
        n_soil_horizons = db%nHorizons(soil_id_l0(k, 1))
      else
        n_soil_horizons = size(soil_id_l0, 2)
      end if
      do h = 1_i4, n_soil_horizons
        if (db%mode == 0_i4) then
          s = soil_id_l0(k, 1)
          j = h
          till = j <= db%nTillHorizons(s)
        else
          s = soil_id_l0(k, h)
          j = 1_i4
          till = h <= db%nTillHorizons(1)
        end if
        bd_theta = db%DbM(s, j)
        if (till) bd_theta = bd_till(s, j, l)
        call feigl_horizon(db%sand(s, j), db%clay(s, j), db%DbM(s, j), bd_theta, till, lai_l0(k), mat_l0(k), &
          mat_range_l0(k), dem_l0(k), slope_l0(k), theta_s, field_cap, ks)
        KsVar_H0(k) = KsVar_H0(k) + theta_s * ks
        KsVar_V0(k) = KsVar_V0(k) + theta_s / ks
        SMs_FC0(k) = SMs_FC0(k) + field_cap
        sms_tot = sms_tot + theta_s
      end do
      SMs_FC0(k) = (sms_tot - SMs_FC0(k)) / sms_tot
      KsVar_H0(k) = KsVar_H0(k) / sms_tot / inch_per_hour_to_centimetre_per_day
      KsVar_V0(k) = sms_tot / KsVar_V0(k) / inch_per_hour_to_centimetre_per_day
    end do
    !$omp end parallel do

    do h = 1_i4, db%n_layers
      !$omp parallel do default(shared) &
      !$omp private(s, l, j, till, w, bd_theta, theta_s, field_cap, ks, dpth_f, dpth_t, thickness, sand_h, bd_h) &
      !$omp schedule(static)
      do k = 1_i4, n_cells
        l = land_cover_l0(k)
        dpth_f = 0.0_dp
        if (h > 1_i4) dpth_f = db%horizon_depth(h - 1_i4)
        dpth_t = db%horizon_depth(h)
        beta0(k) = 0.0_dp
        sms0(k) = 0.0_dp
        fc0(k) = 0.0_dp
        pw0(k) = 0.0_dp
        sand_h = 0.0_dp
        bd_h = 0.0_dp
        if (db%mode == 0_i4) then
          s = soil_id_l0(k, 1)
          if (h == db%n_layers) dpth_t = db%RZdepth(s)
          do j = 1_i4, db%nHorizons(s)
            w = db%Wd(s, h, j)
            till = j <= db%nTillHorizons(s)
            ! Default bulk-density weighting for the infiltration exponent.
            if (till) then
              if (w > 0.0_dp) beta0(k) = beta0(k) + bd_till(s, j, l) * w
            else
              if (w >= 0.0_dp) beta0(k) = beta0(k) + db%DbM(s, j) * w
            end if
            if (w <= 0.0_dp) cycle
            bd_theta = db%DbM(s, j)
            if (till) bd_theta = bd_till(s, j, l)
            call feigl_horizon(db%sand(s, j), db%clay(s, j), db%DbM(s, j), bd_theta, till, lai_l0(k), mat_l0(k), &
              mat_range_l0(k), dem_l0(k), slope_l0(k), theta_s, field_cap, ks)
            sms0(k) = sms0(k) + theta_s * w
            fc0(k) = fc0(k) + field_cap * w
            if (till) then
              pw0(k) = pw0(k) + theta_s * pw_ratio_till(s, j, l) * w
            else
              pw0(k) = pw0(k) + theta_s * pw_ratio(s, j - pw_offset) * w
            end if
            sand_h = sand_h + db%sand(s, j) * w
            bd_h = bd_h + db%DbM(s, j) * w
          end do
        else
          s = soil_id_l0(k, h)
          till = h <= db%nTillHorizons(1)
          bd_theta = db%DbM(s, 1)
          if (till) bd_theta = bd_till(s, 1, l)
          beta0(k) = bd_theta
          call feigl_horizon(db%sand(s, 1), db%clay(s, 1), db%DbM(s, 1), bd_theta, till, lai_l0(k), mat_l0(k), &
            mat_range_l0(k), dem_l0(k), slope_l0(k), theta_s, field_cap, ks)
          sms0(k) = theta_s
          fc0(k) = field_cap
          if (till) then
            pw0(k) = theta_s * pw_ratio_till(s, 1, l)
          else
            pw0(k) = theta_s * pw_ratio(s, 1)
          end if
          sand_h = db%sand(s, 1)
          bd_h = db%DbM(s, 1)
        end if
        thickness = dpth_t - dpth_f
        sms0(k) = sms0(k) * thickness
        fc0(k) = fc0(k) * thickness
        pw0(k) = pw0(k) * thickness
        beta0(k) = beta0(k) * infiltration_shape
        select case (l)
          case (1_i4)
            froots0(k) = feigl_froots_forest(sand_h, bd_h, mat_l0(k))
          case (2_i4)
            froots0(k) = (1.0_dp - root_coeff_impervious**(dpth_t * 0.1_dp)) &
              - (1.0_dp - root_coeff_impervious**(dpth_f * 0.1_dp))
          case default
            froots0(k) = feigl_froots_pervious(slope_l0(k), dem_l0(k))
        end select
        ! A zero weight makes the harmonic mean zero (IEEE limit); upscale it separately.
        ! All three root functions are non-negative for sand >= 1 %, so only zero is expected here.
        has_zero0(k) = 0.0_dp
        if (froots0(k) <= 0.0_dp) then
          has_zero0(k) = 1.0_dp
          froots0(k) = 1.0_dp
        end if
      end do
      !$omp end parallel do

      call upscaler%execute(sms0, L1_SMs(:, h), upscaling_operator=up_h_mean)
      call upscaler%execute(beta0, L1_beta(:, h), upscaling_operator=up_h_mean)
      call upscaler%execute(pw0, L1_PW(:, h), upscaling_operator=up_h_mean)
      call upscaler%execute(fc0, L1_FC(:, h), upscaling_operator=up_h_mean)
      call upscaler%execute(froots0, L1_fRoots(:, h), upscaling_operator=up_h_mean)
      call upscaler%execute(has_zero0, has_zero1, upscaling_operator=up_max)
      where (has_zero1 > 0.5_dp) L1_fRoots(:, h) = 0.0_dp
    end do

    call mpr_constrain_soil_horizons(L1_SMs, L1_FC, L1_PW, L1_fRoots)
    deallocate(beta0, sms0, fc0, pw0, froots0, has_zero0, has_zero1)
  end subroutine mpr_feigl_soil

end module mo_mpr_feigl2026
