!> \file    mo_domain.F90
!> \copydoc mo_domain

!> \brief   Module for a domain container.
!> \version 0.1
!> \authors Sebastian Mueller
!> \date    Aug 2025
!> \copyright Copyright 2005-\today, the mHM Developers, Luis Samaniego, Sabine Attinger: All rights reserved.
!! mHM is released under the LGPLv3+ license \license_note
!> \ingroup f_domain
#include "logging.h"
module mo_domain
#ifdef MHM_WITH_ZARR
  use mo_zarr, only: is_zarr
#endif
  use mo_logging
  use mo_kind, only: i4, i8, dp
  use mo_exchange_type, only: exchange_t
  ! containers
  use mo_input_container, only: input_t
  use mo_meteo_container, only: meteo_t
  use mo_mpr_container, only: mpr_t
  use mo_mhm_container, only: mhm_t
  use mo_mlm_container, only: mlm_t
  use mo_mrm_container, only: mrm_t

  !> \class   domain_t
  !> \brief   Class for a single mHM domain.
  !> \details Store domain instances with the "target" attribute so components can safely point to their exchange.
  type, public :: domain_t
    type(exchange_t) :: exchange !< the exchange container with all exchanged variables for this domain
    type(input_t) :: input !< the input container providing inputs from file or couplers
    type(meteo_t) :: meteo !< the meteorology container providing processed meteorological data
    type(mpr_t) :: mpr !< the MPR container providing parameter fields for the process containers
    type(mhm_t) :: mhm !< the mHM process container calculating vertical hydrological processes
    type(mlm_t) :: mlm !< the mLM process container calculating lake processes
    type(mrm_t) :: mrm !< the mRM process container for routing related processes
    logical :: is_finished = .false. !< whether the time-loop on this domain is finished
  contains
    procedure :: create => domain_create
    procedure :: set_dims => domain_set_dims
    procedure :: configure => domain_configure
    procedure :: prepare_restart => domain_prepare_restart
    procedure :: connect => domain_connect
    procedure :: initialize => domain_initialize
    procedure :: update => domain_update
    procedure :: finalize => domain_finalize
    procedure :: destroy => domain_destroy
  end type domain_t

contains

  !> \brief Create a new domain.
  subroutine domain_create(self, main_file, domain, cwd)
    class(domain_t), intent(inout), target :: self ! needs "target" so components can safely point to "exchange"
    character(*), intent(in), optional :: main_file !< file containing the main namelists
    integer(i4), intent(in), optional :: domain !< domain ID of the current domain in the configuration arrays (1 by default)
    character(len=*), intent(in), optional :: cwd !< current working directory to set relative paths
    log_info(*) "CREATE DOMAIN"
    call self%exchange%create(main_file=main_file, domain=domain, cwd=cwd)
    ! set exchange pointer in components
    self%input%exchange => self%exchange
    self%meteo%exchange => self%exchange
    self%mpr%exchange => self%exchange
    self%mhm%exchange => self%exchange
    self%mlm%exchange => self%exchange
    self%mrm%exchange => self%exchange
    call self%set_dims()
  end subroutine domain_create

  !> \brief Set runtime dimensions on all generated namelist configs owned by this domain.
  subroutine domain_set_dims(self)
    class(domain_t), intent(inout), target :: self
    log_info(*) "SET NAMELIST DIMENSIONS"
    call self%exchange%set_dims()
    call self%input%set_dims()
    call self%meteo%set_dims()
    call self%mpr%set_dims()
    call self%mhm%set_dims()
    call self%mlm%set_dims()
    call self%mrm%set_dims()
  end subroutine domain_set_dims

  !> \brief Configure the domain.
  subroutine domain_configure(self, main_file, para_file, out_file)
    class(domain_t), intent(inout), target :: self ! needs "target" so components can safely point to "exchange"
    character(*), intent(in), optional :: main_file !< file containing the main namelists
    character(*), intent(in), optional :: para_file !< file containing the parameter namelists
    character(*), intent(in), optional :: out_file !< file containing the output namelists
    character(:), allocatable :: domain_main_file
    log_info(*) "CONFIGURE COMPONENTS"
    call self%exchange%configure(main_file=main_file, para_file=para_file)
    ! handle domain reading for separate directories
    if (self%exchange%from_dirs) then
      domain_main_file = trim(self%exchange%config%domain%domain_nmls(self%exchange%domain_id))
    else if (present(main_file)) then
      domain_main_file = main_file
    end if
    ! else domain_main_file is un-allocated and seen as "not present" by optional dummy arguments
    call self%input%configure(domain_main_file)
    call self%mpr%configure(domain_main_file)
    call self%meteo%configure(domain_main_file)
    call self%mhm%configure(domain_main_file, out_file)
    call self%mlm%configure(domain_main_file, out_file)
    call self%mrm%configure(domain_main_file, out_file)
    call self%exchange%parameters%seal()
    call self%exchange%partition%init()
    if (self%exchange%partition%workers > 1) then
      if (self%exchange%n_domains /= 1 .or. self%mrm%active .or. self%mlm%active .or. self%input%fdir%provided) &
        error stop "MPI requires a single land domain without routing, flow direction or lakes"
      if (self%mpr%read_restart .or. self%mpr%write_restart .or. self%mhm%io%read_restart .or. self%mhm%io%write_restart) &
        error stop "Distributed restarts are not supported"
      if (.not.self%input%pre%provided) error stop "MPI requires a precipitation store"
#ifdef MHM_WITH_ZARR
      if (self%mhm%io%output_active) then
        if (.not.is_zarr(self%mhm%io%output_path)) error stop "MPI requires .zarr output"
      end if
#endif
      call self%exchange%partition%select_window(self%input%pre%path,self%input%pre%name)
    end if
  end subroutine domain_configure

  !> \brief Restore restart-owned model definition before fields are connected.
  subroutine domain_prepare_restart(self)
    class(domain_t), intent(inout), target :: self
    log_info(*) "PREPARE RESTART"
    call self%input%prepare_restart()
    if (self%mpr%active) call self%mpr%prepare_restart()
    if (self%meteo%active) call self%meteo%prepare_restart()
    if (self%mhm%active) call self%mhm%prepare_restart()
    if (self%mlm%active) call self%mlm%prepare_restart()
    if (self%mrm%active) call self%mrm%prepare_restart()
  end subroutine domain_prepare_restart

  !> \brief Connect the domain components.
  !> \details Check for dependencies and connect exchanged arrays between components after configuration.
  subroutine domain_connect(self)
    class(domain_t), intent(inout), target :: self ! needs "target" so components can safely point to "exchange"
    integer(i4) :: scale
    log_info(*) "CONNECT COMPONENTS"
    call self%input%connect()
    if (self%exchange%partition%workers > 1) then
      ! Each rank must own whole L1 aggregation footprints, including at the outer edges.
      associate (l0 => self%exchange%level0_land, l2 => self%exchange%level2, part => self%exchange%partition)
        if (.not.l0%is_matching(l2,tol=1.e-5_dp)) error stop "MPI requires matching L0 and L2 grids and masks"
        scale = nint(self%exchange%level1_resolution/l0%cellsize)
        if (scale < 1 .or. abs(scale*l0%cellsize-self%exchange%level1_resolution)>1.e-5_dp) &
          error stop "MPI requires an integral L1 to L0 cell size ratio"
        if (any(mod(part%chunks(:2),scale) /= 0) .or. any(mod(part%extent,scale) /= 0)) &
          error stop "MPI input tiles and domain must contain whole L1 cells"
        if (scale > 1 .and. (self%input%hydro_mask%provided .or. self%input%runoff%provided)) &
          error stop "Coarse MPI grids require an L1 mask derived from L0 and no external runoff"
        call self%exchange%partition%validate(l0%ncells)
      end associate
    end if
    if (self%mpr%active) call self%mpr%connect()
    if (self%meteo%active) call self%meteo%connect()
    if (self%mhm%active) call self%mhm%connect()
    if (self%mlm%active) call self%mlm%connect()
    if (self%mrm%active) call self%mrm%connect()
  end subroutine domain_connect

  !> \brief Initialize the domain and do the initial state calculations in the components.
  subroutine domain_initialize(self, parameters)
    class(domain_t), intent(inout), target :: self
    !> a set of global parameter (gamma) to run mHM, DIMENSION [no. of global_Parameters]
    real(dp), dimension(:), optional, intent(in) :: parameters
    log_info(*) "INITIALIZE DOMAIN"
    call self%exchange%initialize(parameters)
    call self%input%initialize()
    if (self%mpr%active) call self%mpr%initialize()
    if (self%meteo%active) call self%meteo%initialize()
    if (self%mhm%active) call self%mhm%initialize()
    if (self%mlm%active) call self%mlm%initialize()
    if (self%mrm%active) call self%mrm%initialize()
    if (self%exchange%partition%profile) call system_clock(self%exchange%partition%loop_ticks)
  end subroutine domain_initialize

  !> \brief Update the domain for the current time step.
  subroutine domain_update(self)
    class(domain_t), intent(inout), target :: self
    integer(i8) :: before, after
    call self%exchange%update()
    if (self%exchange%partition%profile) call system_clock(before)
    call self%input%update()
    if (self%exchange%partition%profile) then
      call system_clock(after)
      self%exchange%partition%read_ticks = self%exchange%partition%read_ticks + after-before
    end if
    if (self%mpr%active) call self%mpr%update()
    if (self%meteo%active) call self%meteo%update()
    if (self%mhm%active) call self%mhm%update()
    if (self%mlm%active) call self%mlm%update()
    if (self%mrm%active) call self%mrm%update()
  end subroutine domain_update

  !> \brief Finalize the domain and its components after the simulation.
  subroutine domain_finalize(self)
    class(domain_t), intent(inout), target :: self
    log_info(*) "FINALIZE COMPONENTS"
    call self%input%finalize()
    if (self%mpr%active) call self%mpr%finalize()
    if (self%meteo%active) call self%meteo%finalize()
    if (self%mhm%active) call self%mhm%finalize()
    if (self%mlm%active) call self%mlm%finalize()
    if (self%mrm%active) call self%mrm%finalize()
    call self%exchange%partition%report()
  end subroutine domain_finalize

  !> \brief Release publications and component-owned runtime data after all finalizers have completed.
  subroutine domain_destroy(self)
    class(domain_t), intent(inout), target :: self
    log_info(*) "DESTROY COMPONENTS"
    call self%exchange%destroy()
    ! destroy in reverse order
    if (self%mrm%active) call self%mrm%destroy()
    if (self%mlm%active) call self%mlm%destroy()
    if (self%mhm%active) call self%mhm%destroy()
    if (self%meteo%active) call self%meteo%destroy()
    if (self%mpr%active) call self%mpr%destroy()
    call self%input%destroy()
  end subroutine domain_destroy

end module mo_domain
