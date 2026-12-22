! Interstitial scheme that runs inside the PUMAS microphysics subcycle loop.
! Accumulates single-substep tendencies onto host tendency arrays and, when
! micro_mg_num_steps > 1, updates the local PUMAS working state for the next
! substep (mirroring CAM7's micro_pumas_cam.F90 substep loop + physics_update).
module pumas_substep_update

  implicit none
  private

  public :: pumas_substep_update_init
  public :: pumas_substep_update_run

  ! Constituent indices looked up in _init for qmin flooring
  integer :: ix_airq     = -1
  integer :: ix_cldliq   = -1
  integer :: ix_cldice   = -1
  integer :: ix_rainliq  = -1
  integer :: ix_snowice  = -1
  integer :: ix_graupice = -1
  integer :: ix_numgraup = -1

contains

  !> \section arg_table_pumas_substep_update_init Argument Table
  !! \htmlinclude arg_table_pumas_substep_update_init.html
  subroutine pumas_substep_update_init(errmsg, errcode)
    use ccpp_scheme_utils, only: ccpp_constituent_index

    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errcode

    errmsg  = ''
    errcode = 0

    call ccpp_constituent_index( &
         'water_vapor_mixing_ratio_wrt_moist_air_and_condensed_water', &
         ix_airq, errmsg=errmsg, errcode=errcode)
    if (errcode /= 0) return

    call ccpp_constituent_index( &
         'cloud_liquid_water_mixing_ratio_wrt_moist_air_and_condensed_water', &
         ix_cldliq, errmsg=errmsg, errcode=errcode)
    if (errcode /= 0) return

    call ccpp_constituent_index( &
         'cloud_ice_mixing_ratio_wrt_moist_air_and_condensed_water', &
         ix_cldice, errmsg=errmsg, errcode=errcode)
    if (errcode /= 0) return

    call ccpp_constituent_index( &
         'rain_mixing_ratio_wrt_moist_air_and_condensed_water', &
         ix_rainliq, errmsg=errmsg, errcode=errcode)
    if (errcode /= 0) return

    call ccpp_constituent_index( &
         'snow_mixing_ratio_wrt_moist_air_and_condensed_water', &
         ix_snowice, errmsg=errmsg, errcode=errcode)
    if (errcode /= 0) return

    call ccpp_constituent_index( &
         'graupel_water_mixing_ratio_wrt_moist_air_and_condensed_water', &
         ix_graupice, errmsg=errmsg, errcode=errcode)
    if (errcode /= 0) return

    call ccpp_constituent_index( &
         'mass_number_concentration_of_graupel_particles_in_moist_air_and_condensed_water', &
         ix_numgraup, errmsg=errmsg, errcode=errcode)
    if (errcode /= 0) return

  end subroutine pumas_substep_update_init

  !> \section arg_table_pumas_substep_update_run Argument Table
  !! \htmlinclude arg_table_pumas_substep_update_run.html
  subroutine pumas_substep_update_run(ncol, micro_nlev, trop_cloud_top_lev, &
                   micro_mg_num_steps, pumas_timestep, do_cldice,           &
                   cpairv, qmin,                                            &
                   pumas_airT_tend, pumas_airq_tend,                        &
                   pumas_cldliq_tend, pumas_cldice_tend,                    &
                   pumas_numliq_tend, pumas_numice_tend,                    &
                   pumas_rainliq_tend, pumas_snowice_tend,                  &
                   pumas_numrain_tend, pumas_numsnow_tend,                  &
                   pumas_graupice_tend, pumas_numgraup_tend,                &
                   airT_tend, airq_tend, cldliq_tend, cldice_tend,          &
                   numliq_tend, numice_tend, rainliq_tend, snowice_tend,    &
                   numrain_tend, numsnow_tend, graupice_tend,               &
                   numgraup_tend,                                           &
                   pumas_airT, pumas_airq, pumas_cldliq, pumas_cldice,      &
                   pumas_numliq, pumas_numice, pumas_rainliq,               &
                   pumas_snowice, pumas_numrain, pumas_numsnow,             &
                   pumas_graupice_state, pumas_numgraup_state,              &
                   errmsg, errcode)

    use ccpp_kinds,  only: kind_phys
    use pumas_kinds, only: pumas_r8 => kind_r8

    integer,         intent(in)    :: ncol
    integer,         intent(in)    :: micro_nlev
    integer,         intent(in)    :: trop_cloud_top_lev
    integer,         intent(in)    :: micro_mg_num_steps
    real(pumas_r8),  intent(in)    :: pumas_timestep
    logical,         intent(in)    :: do_cldice
    real(kind_phys), intent(in)    :: cpairv(:, :)
    real(kind_phys), intent(in)    :: qmin(:)

    ! Single-substep tendencies from micro_pumas_ccpp
    real(pumas_r8),  intent(in)    :: pumas_airT_tend(:, :)
    real(pumas_r8),  intent(in)    :: pumas_airq_tend(:, :)
    real(pumas_r8),  intent(in)    :: pumas_cldliq_tend(:, :)
    real(pumas_r8),  intent(in)    :: pumas_cldice_tend(:, :)
    real(pumas_r8),  intent(in)    :: pumas_numliq_tend(:, :)
    real(pumas_r8),  intent(in)    :: pumas_numice_tend(:, :)
    real(pumas_r8),  intent(in)    :: pumas_rainliq_tend(:, :)
    real(pumas_r8),  intent(in)    :: pumas_snowice_tend(:, :)
    real(pumas_r8),  intent(in)    :: pumas_numrain_tend(:, :)
    real(pumas_r8),  intent(in)    :: pumas_numsnow_tend(:, :)
    real(pumas_r8),  intent(in)    :: pumas_graupice_tend(:, :)
    real(pumas_r8),  intent(in)    :: pumas_numgraup_tend(:, :)

    ! Accumulated host tendencies (zeroed before subcycle, scaled after subcycle)
    real(kind_phys), intent(inout) :: airT_tend(:, :)
    real(kind_phys), intent(inout) :: airq_tend(:, :)
    real(kind_phys), intent(inout) :: cldliq_tend(:, :)
    real(kind_phys), intent(inout) :: cldice_tend(:, :)
    real(kind_phys), intent(inout) :: numliq_tend(:, :)
    real(kind_phys), intent(inout) :: numice_tend(:, :)
    real(kind_phys), intent(inout) :: rainliq_tend(:, :)
    real(kind_phys), intent(inout) :: snowice_tend(:, :)
    real(kind_phys), intent(inout) :: numrain_tend(:, :)
    real(kind_phys), intent(inout) :: numsnow_tend(:, :)
    real(kind_phys), intent(inout) :: graupice_tend(:, :)
    real(kind_phys), intent(inout) :: numgraup_tend(:, :)

    ! Local PUMAS working state updated between substeps.
    ! NOTE (CAM7 BFB parity): pumas_graupice and pumas_numgraup passed into
    ! micro_pumas_ccpp are intentionally NOT refreshed across substeps, matching
    ! CAM7 micro_pumas_cam.F90 (where state_loc_graup/state_loc_numgraup are
    ! copied before the substep loop and not updated). pumas_graupice_state and
    ! pumas_numgraup_state track state_loc%q(:,:,ixgraupel/ixnumgraupel), which
    ! CAM7's physics_update does update for post-loop optics and diagnostics.
    real(pumas_r8),  intent(inout) :: pumas_airT(:, :)
    real(pumas_r8),  intent(inout) :: pumas_airq(:, :)
    real(pumas_r8),  intent(inout) :: pumas_cldliq(:, :)
    real(pumas_r8),  intent(inout) :: pumas_cldice(:, :)
    real(pumas_r8),  intent(inout) :: pumas_numliq(:, :)
    real(pumas_r8),  intent(inout) :: pumas_numice(:, :)
    real(pumas_r8),  intent(inout) :: pumas_rainliq(:, :)
    real(pumas_r8),  intent(inout) :: pumas_snowice(:, :)
    real(pumas_r8),  intent(inout) :: pumas_numrain(:, :)
    real(pumas_r8),  intent(inout) :: pumas_numsnow(:, :)
    real(pumas_r8),  intent(inout) :: pumas_graupice_state(:, :)
    real(pumas_r8),  intent(inout) :: pumas_numgraup_state(:, :)

    character(len=*), intent(out)  :: errmsg
    integer,          intent(out)  :: errcode

    ! Number concentration clamp bounds matching clamp_number_concentrations / CAM physics_update
    real(pumas_r8), parameter :: num_qmin = 1.0e-12_pumas_r8
    real(pumas_r8), parameter :: num_qmax = 1.0e10_pumas_r8

    integer :: i, k, k_host

    errmsg  = ''
    errcode = 0

    ! Check per-substep ice number tendency when cloud ice is disabled (matches CAM7)
    if (.not. do_cldice) then
       if (any(pumas_numice_tend(:ncol, :) /= 0.0_pumas_r8)) then
          errcode = 1
          errmsg = 'pumas_substep_update_run: ERROR - PUMAS microphysics is configured' // &
               ' not to prognose cloud ice, but micro_pumas_ccpp_run has ice number tendencies.'
          return
       end if
    end if

    ! Accumulate single-substep tendencies onto host levels (mirrors physics_ptend_sum)
    airT_tend(:ncol, trop_cloud_top_lev:) = airT_tend(:ncol, trop_cloud_top_lev:) + &
         real(pumas_airT_tend(:ncol, :), kind_phys)
    airq_tend(:ncol, trop_cloud_top_lev:) = airq_tend(:ncol, trop_cloud_top_lev:) + &
         real(pumas_airq_tend(:ncol, :), kind_phys)
    cldliq_tend(:ncol, trop_cloud_top_lev:) = cldliq_tend(:ncol, trop_cloud_top_lev:) + &
         real(pumas_cldliq_tend(:ncol, :), kind_phys)
    cldice_tend(:ncol, trop_cloud_top_lev:) = cldice_tend(:ncol, trop_cloud_top_lev:) + &
         real(pumas_cldice_tend(:ncol, :), kind_phys)
    numliq_tend(:ncol, trop_cloud_top_lev:) = numliq_tend(:ncol, trop_cloud_top_lev:) + &
         real(pumas_numliq_tend(:ncol, :), kind_phys)
    numice_tend(:ncol, trop_cloud_top_lev:) = numice_tend(:ncol, trop_cloud_top_lev:) + &
         real(pumas_numice_tend(:ncol, :), kind_phys)
    rainliq_tend(:ncol, trop_cloud_top_lev:) = rainliq_tend(:ncol, trop_cloud_top_lev:) + &
         real(pumas_rainliq_tend(:ncol, :), kind_phys)
    snowice_tend(:ncol, trop_cloud_top_lev:) = snowice_tend(:ncol, trop_cloud_top_lev:) + &
         real(pumas_snowice_tend(:ncol, :), kind_phys)
    numrain_tend(:ncol, trop_cloud_top_lev:) = numrain_tend(:ncol, trop_cloud_top_lev:) + &
         real(pumas_numrain_tend(:ncol, :), kind_phys)
    numsnow_tend(:ncol, trop_cloud_top_lev:) = numsnow_tend(:ncol, trop_cloud_top_lev:) + &
         real(pumas_numsnow_tend(:ncol, :), kind_phys)
    graupice_tend(:ncol, trop_cloud_top_lev:) = graupice_tend(:ncol, trop_cloud_top_lev:) + &
         real(pumas_graupice_tend(:ncol, :), kind_phys)
    numgraup_tend(:ncol, trop_cloud_top_lev:) = numgraup_tend(:ncol, trop_cloud_top_lev:) + &
         real(pumas_numgraup_tend(:ncol, :), kind_phys)

    ! Update local PUMAS working state between substeps (mirrors physics_update on state_loc)
    if (micro_mg_num_steps > 1) then
       do k = 1, micro_nlev
          k_host = k + trop_cloud_top_lev - 1
          do i = 1, ncol
             pumas_airT(i, k) = pumas_airT(i, k) + &
                  (pumas_airT_tend(i, k) * pumas_timestep / real(cpairv(i, k_host), pumas_r8))
          end do
       end do

       call update_with_qmin(ncol, micro_nlev, pumas_timestep, ix_airq, qmin, &
            pumas_airq_tend, pumas_airq)
       call update_with_qmin(ncol, micro_nlev, pumas_timestep, ix_cldliq, qmin, &
            pumas_cldliq_tend, pumas_cldliq)
       call update_with_qmin(ncol, micro_nlev, pumas_timestep, ix_cldice, qmin, &
            pumas_cldice_tend, pumas_cldice)
       call update_with_qmin(ncol, micro_nlev, pumas_timestep, ix_rainliq, qmin, &
            pumas_rainliq_tend, pumas_rainliq)
       call update_with_qmin(ncol, micro_nlev, pumas_timestep, ix_snowice, qmin, &
            pumas_snowice_tend, pumas_snowice)
       call update_with_qmin(ncol, micro_nlev, pumas_timestep, ix_graupice, qmin, &
            pumas_graupice_tend, pumas_graupice_state)
       call update_with_qmin(ncol, micro_nlev, pumas_timestep, ix_numgraup, qmin, &
            pumas_numgraup_tend, pumas_numgraup_state)

       call update_with_clamp(ncol, micro_nlev, pumas_timestep, num_qmin, num_qmax, &
            pumas_numliq_tend, pumas_numliq)
       call update_with_clamp(ncol, micro_nlev, pumas_timestep, num_qmin, num_qmax, &
            pumas_numice_tend, pumas_numice)
       call update_with_clamp(ncol, micro_nlev, pumas_timestep, num_qmin, num_qmax, &
            pumas_numrain_tend, pumas_numrain)
       call update_with_clamp(ncol, micro_nlev, pumas_timestep, num_qmin, num_qmax, &
            pumas_numsnow_tend, pumas_numsnow)
    end if

  end subroutine pumas_substep_update_run

  subroutine update_with_qmin(ncol, nlev, dt, ix, qmin, tend, field)
    use ccpp_kinds,  only: kind_phys
    use pumas_kinds, only: pumas_r8 => kind_r8

    integer,         intent(in)    :: ncol
    integer,         intent(in)    :: nlev
    real(pumas_r8),  intent(in)    :: dt
    integer,         intent(in)    :: ix
    real(kind_phys), intent(in)    :: qmin(:)
    real(pumas_r8),  intent(in)    :: tend(:, :)
    real(pumas_r8),  intent(inout) :: field(:, :)

    real(pumas_r8) :: qmin_val
    integer        :: i, k

    do k = 1, nlev
       do i = 1, ncol
          field(i, k) = field(i, k) + (tend(i, k) * dt)
       end do
    end do

    if (ix > 0) then
       qmin_val = real(qmin(ix), pumas_r8)
       do k = 1, nlev
          do i = 1, ncol
             if (field(i, k) < qmin_val) then
                field(i, k) = qmin_val
             end if
          end do
       end do
    end if

  end subroutine update_with_qmin

  subroutine update_with_clamp(ncol, nlev, dt, qmin_val, qmax_val, tend, field)
    use pumas_kinds, only: pumas_r8 => kind_r8

    integer,        intent(in)    :: ncol
    integer,        intent(in)    :: nlev
    real(pumas_r8), intent(in)    :: dt
    real(pumas_r8), intent(in)    :: qmin_val
    real(pumas_r8), intent(in)    :: qmax_val
    real(pumas_r8), intent(in)    :: tend(:, :)
    real(pumas_r8), intent(inout) :: field(:, :)

    integer :: i, k

    do k = 1, nlev
       do i = 1, ncol
          field(i, k) = field(i, k) + (tend(i, k) * dt)
          if (field(i, k) < qmin_val) then
             field(i, k) = qmin_val
          else if (field(i, k) > qmax_val) then
             field(i, k) = qmax_val
          end if
       end do
    end do

  end subroutine update_with_clamp

end module pumas_substep_update
