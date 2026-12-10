!***********************************************************************
!     Perform the MODFLOW budget procedure for PRMS soil zone
!***********************************************************************
      MODULE GSFBUDGET
!   Local Variables
      character(len=*), parameter :: MODDESC = 'GSFLOW Output Budget Summary'
      character(len=13), parameter :: MODNAME = 'gsflow_budget'
      character(len=*), parameter :: Version_gsflow_budget = '2026-05-06' ! RCHfix_bounds_NODEFIX
      INTEGER, SAVE :: Nreach
      INTEGER, SAVE :: Vbnm_index(14)
      DOUBLE PRECISION, SAVE :: Gw_bnd_in, Gw_bnd_out, Well_in, Well_out, Basin_actetgw, Basin_fluxchange
      DOUBLE PRECISION, SAVE, ALLOCATABLE :: Fluxchange(:)
      DOUBLE PRECISION, ALLOCATABLE :: rchrej_by_node(:)
      DOUBLE PRECISION, ALLOCATABLE :: gwdis_by_node(:)
!   Declared Variables
      DOUBLE PRECISION, SAVE :: Total_pump, Total_pump_cfs, StreamExchng2Sat_Q, Stream2Unsat_Q, Sat_S
      DOUBLE PRECISION, SAVE :: Stream_inflow, Basin_gw2sm, NetBoundaryFlow2Sat_Q
      DOUBLE PRECISION, SAVE :: Unsat_S, Sat_dS, LakeExchng2Sat_Q, Lake2Unsat_Q, Basin_szreject
      REAL, SAVE, ALLOCATABLE :: Reach_cfs(:), Reach_wse(:), Streamflow_sfr(:), Seepage_reach_sfr(:), Seepage_segment_sfr(:)
      REAL, SAVE, ALLOCATABLE :: Gw2sm(:), Actet_gw(:), Actet_tot_gwsz(:), Rej_recharge_hru(:)
      END MODULE GSFBUDGET

!     ******************************************************************
!     Budget module to convert PRMS & MODFLOW states for use by GSFLOW
!     ******************************************************************
      INTEGER FUNCTION gsflow_budget()
      USE PRMS_CONSTANTS, ONLY: ACTIVE, SAVE_INIT, READ_INIT, RUN, DECL, INIT, CLEAN
      USE PRMS_MODULE, ONLY: Process_flag, Save_vars_to_file, Init_vars_from_file
      IMPLICIT NONE
! Functions
      INTEGER, EXTERNAL :: gsfbuddecl, gsfbudinit, gsfbudrun
      EXTERNAL :: gsflow_budget_restart
!***********************************************************************
      gsflow_budget = 0

      IF ( Process_flag==RUN ) THEN
        gsflow_budget = gsfbudrun()
      ELSEIF ( Process_flag==DECL ) THEN
        gsflow_budget = gsfbuddecl()
      ELSEIF ( Process_flag==INIT ) THEN
        IF ( Init_vars_from_file>0 ) CALL gsflow_budget_restart(READ_INIT)
        gsflow_budget = gsfbudinit()
      ELSEIF ( Process_flag==CLEAN ) THEN
        IF ( Save_vars_to_file==ACTIVE ) CALL gsflow_budget_restart(SAVE_INIT)
      ENDIF

      END FUNCTION gsflow_budget

!***********************************************************************
!     gsfbuddecl - set up parameters
!   Declared Parameters
!     hru_area, gvr_hru_id, gvr_cell_id, lake_hru_id
!***********************************************************************
      INTEGER FUNCTION gsfbuddecl()
      USE GSFBUDGET
      use PRMS_MMFAPI, only: declvar_dble, declvar_real
      use PRMS_READ_PARAM_FILE, only: getdim
      USE PRMS_MODULE, ONLY: Nhru, Nsegment, Nhrucell
      use prms_utils, only: print_module, read_error
      IMPLICIT NONE
!***********************************************************************
      gsfbuddecl = 0

      CALL print_module(MODDESC, MODNAME, Version_gsflow_budget)

      Nreach = getdim('nreach')
      IF ( Nreach==-1 ) CALL read_error(6, 'nreach')

! Declared Variables
      CALL declvar_dble(MODNAME, 'NetBoundaryFlow2Sat_Q', 'one', 1, &
     &     'Volumetric flow rate to the saturated zone along the external boundary'// &
     &     ' (negative value is flow out of model domain)', &
     &     'L3/T', NetBoundaryFlow2Sat_Q)

      CALL declvar_dble(MODNAME, 'StreamExchng2Sat_Q', 'one', 1, &
     &     'Volumetric flow rate of exchange between streams and the saturated'// &
     &     ' zone (value is equal to Strm2UZGW minus SatDisch2Stream_Q, where a'// &
     &     ' negative value indicates a net loss from streams)', &
     &     'L3/T', StreamExchng2Sat_Q)

      CALL declvar_dble(MODNAME, 'Stream2Unsat_Q', 'one', 1, &
     &     'Volumetric flow rate between streams and the unsaturated'// &
     &     ' zone (value is equal to Strm2UZGW minus SatDisch2Stream_Q, where a'// &
     &     ' negative value indicates a net loss from streams)', &
     &     'L3/T', Stream2Unsat_Q)

      CALL declvar_dble(MODNAME, 'LakeExchng2Sat_Q', 'one', 1, &
     &     'Volumetric flow rate of exchange between lakes and the saturated'// &
     &     ' zone (value is equal to Strm2UZGW minus SatDisch2Stream_Q, where a'// &
     &     ' negative value indicates a net loss from streams)', &
     &     'L3/T', LakeExchng2Sat_Q)

      CALL declvar_dble(MODNAME, 'Lake2Unsat_Q', 'one', 1, &
     &     'Volumetric flow rate between lakes and the unsaturated'// &
     &     ' zone (value is equal to Strm2UZGW minus SatDisch2Stream_Q, where a'// &
     &     ' negative value indicates a net loss from streams)', &
     &     'L3/T', Lake2Unsat_Q)

      CALL declvar_dble(MODNAME, 'stream_inflow', 'one', 1, &
     &     'Specified volumetric stream flow rate into model ', &
     &     'L3/T', Stream_inflow)

      CALL declvar_dble(MODNAME, 'Unsat_S', 'one', 1, &
     &     'Volume of water in the unsaturated zone', &
     &     'L3', Unsat_S)

      CALL declvar_dble(MODNAME, 'Sat_S', 'one', 1, &
     &     'Volume of water in the saturated zone', &
     &     'L3', Sat_S)

      CALL declvar_dble(MODNAME, 'Sat_dS', 'one', 1, &
     &     'Change in saturated-zone storage', &
     &     'L3', Sat_dS)

      CALL declvar_dble(MODNAME, 'total_pump', 'one', 1, &
     &     'Total pumping from all cells', &
     &     'L3', Total_pump)

      CALL declvar_dble(MODNAME, 'total_pump_cfs', 'one', 1, &
     &     'Total pumping from all cells', &
     &     'cfs', Total_pump_cfs)

      ALLOCATE (Reach_cfs(Nreach))
      CALL declvar_real(MODNAME, 'reach_cfs', 'nreach', Nreach, &
     &     'Stream flow leaving each stream reach', &
     &     'cfs', Reach_cfs)

      ALLOCATE (Reach_wse(Nreach))
      CALL declvar_real(MODNAME, 'reach_wse', 'nreach', Nreach, &
     &     'Water surface elevation in each stream reach', &
     &     'L', Reach_wse)

      CALL declvar_dble(MODNAME, 'basin_gw2sm', 'one', 1, &
     &     'Basin average water exfiltrated from groundwater (RCH seepage-face discharge)'// &
     &     ' and added to soil zone', &
     &     'inches', Basin_gw2sm)

      CALL declvar_dble(MODNAME, 'basin_szreject', 'one', 1, &
     &     'Basin average recharge from SZ rejected by RCH seepage-face/ponding constraint', &
     &     'inches', Basin_szreject)

      ALLOCATE (Gw2sm(Nhru))
      CALL declvar_real(MODNAME, 'gw2sm', 'nhru', Nhru, &
     &     'HRU average groundwater discharge (RCH seepage-face discharge) added back to soil zone', &
     &     'inches', Gw2sm)

      ALLOCATE (Actet_gw(Nhru))
      CALL declvar_real(MODNAME, 'actet_gw', 'nhru', Nhru, &
     &     'Actual ET from each GW cell', &
     &     'inches', Actet_gw)

      ALLOCATE (Actet_tot_gwsz(Nhru))
      CALL declvar_real(MODNAME, 'actet_tot_gwsz', 'nhru', Nhru, &
     &     'Total actual ET from each GW cell and PRMS soil zone', &
     &     'inches', Actet_tot_gwsz)

      if ( Nsegment>0 ) then
        ALLOCATE (Streamflow_sfr(Nsegment))
        CALL declvar_real(MODNAME, 'streamflow_sfr', 'nsegment', Nsegment, &
     &       'Streamflow as computed by SFR for each segment', &
     &       'cfs', Streamflow_sfr)

        ALLOCATE (Seepage_reach_sfr(Nreach))
        CALL declvar_real(MODNAME, 'seepage_reach_sfr', 'nreach', Nreach, &
     &       'Seepage as computed by SFR for each reach', &
     &       'cfs', Seepage_reach_sfr)

        ALLOCATE (Seepage_segment_sfr(Nsegment))
        CALL declvar_real(MODNAME, 'seepage_segment_sfr', 'nsegment', Nsegment, &
     &       'Seepage as computed by SFR for each segment', &
     &       'cfs', Seepage_segment_sfr)
      else
          ALLOCATE (Streamflow_sfr(1))
          ALLOCATE (Seepage_reach_sfr(1))
          ALLOCATE (Seepage_segment_sfr(1))
      endif

      ALLOCATE ( Rej_recharge_hru(Nhru) )
      CALL declvar_real(MODNAME, 'rej_recharge_hru', 'nhru', Nhru, &
     &     'HRU average recharge rejected by RCH seepage-face/ponding constraint', &
     &     'inches', Rej_recharge_hru)

      ALLOCATE ( Fluxchange(Nhrucell) )
      CALL declvar_dble(MODNAME, 'fluxchange', 'nhru', Nhrucell, &
     &     'Change in groundwater flux between iterations for each HRU', &
     &     'inches', Fluxchange)

      END FUNCTION gsfbuddecl

!***********************************************************************
!     gsfbudinit - Initialize GSFBUDGET module - get parameter values
!***********************************************************************
      INTEGER FUNCTION gsfbudinit()
      USE PRMS_CONSTANTS, ONLY: ERROR_dim
      USE GSFBUDGET
      USE PRMS_MODULE, ONLY: Init_vars_from_file
      USE GWFSFRMODULE, ONLY: NSTRM
!      USE GWFUZFMODULE, ONLY: UZTSRAT
      USE GLOBAL, ONLY: NODES
      IMPLICIT NONE
!***********************************************************************
      gsfbudinit = 0

      IF ( Nreach/=NSTRM ) THEN
        PRINT *, 'ERROR, nreach must equal to NSTRM', Nreach, NSTRM
        ERROR STOP ERROR_dim
      ENDIF

      Reach_cfs = 0.0 ! dimension NSTRM
      Reach_wse = 0.0 ! dimension NSTRM
      IF ( Init_vars_from_file==0 ) THEN
        Unsat_S = 0.0D0
!        Unsat_S = UZTSRAT(6)
        Sat_dS = 0.0D0
        StreamExchng2Sat_Q = 0.0D0
        Stream2Unsat_Q = 0.0D0
        LakeExchng2Sat_Q = 0.0D0
        Lake2Unsat_Q = 0.0D0
        Stream_inflow = 0.0D0
        Basin_gw2sm = 0.0D0
        Total_pump = 0.0D0
        Total_pump_cfs = 0.0D0
      ENDIF

      Gw2sm = 0.0 ! dimension nhru
      Actet_tot_gwsz = 0.0 ! dimension nhru
      Actet_gw = 0.0

!  Set the volume budget indicies to -1 anytime "init" is called.
!  This will make "run" figure out the vbnm order.
      Vbnm_index = -1
      ALLOCATE(rchrej_by_node(NODES))
      ALLOCATE(gwdis_by_node(NODES))

      END FUNCTION gsfbudinit

!***********************************************************************
! Compute basin budget for GSFLOW
! adjust gravity flow storage with last gw2sm and rej_recharge_hru
!***********************************************************************
      INTEGER FUNCTION gsfbudrun()
      USE PRMS_CONSTANTS, ONLY: DNEARZERO, CLOSEZERO, ACTIVE, SWALE
      USE GSFBUDGET
      USE GSFMODFLOW, ONLY: Mfl2_to_acre, Mfl3t_to_cfs, Mfl_to_inch, Mfl_to_inch_delt
      USE GSFIUNIT, ONLY: UZF_active
      USE PRMS_MODULE, ONLY: Nhrucell, Gvr_cell_id, Have_lakes, Hru_type, &
                             activeHru_inactiveCell, gw2dprst_swale_flag, Have_swales
      USE GWFBASMODULE, ONLY: VBVL, DELT
!      USE GWFUZFMODULE, ONLY: UZTSRAT
      USE GWFLAKMODULE, ONLY: EVAP, SURFA
!Warning, modifies Basin_gwflow_cfs, Basin_cfs, Basin_cms, Basin_stflow,
!                  Basin_ssflow_cfs, Basin_sroff_cfs
      USE PRMS_BASIN, ONLY: Active_hrus, Hru_route_order, Active_area, &
     &    Basin_area_inv, Hru_area, Lake_hru_id, Lake_area, Hru_area_dble
      USE PRMS_FLOWVARS, ONLY: Basin_ssflow, Basin_lakeevap, Hru_actet, Basin_sroff, &
     &    Basin_actet, Basin_ssstor, Ssres_stor, Slow_stor, Basin_ssflow_cfs, Basin_sroff_cfs, &
     &    Basin_gwflow_cfs, Pref_flow_stor, Gravity_stor_res
      USE PRMS_SET_TIME, ONLY: Cfs_conv
      !Warning, modifies Basin_ssstor and Gw2sm_grav
      USE PRMS_SRUNOFF, ONLY: Gw2dprst
      USE PRMS_SOILZONE, ONLY: Hrucheck, Gvr_hru_id, Basin_slstor, Gw2sm_grav, Gvr_hru_pct_adjusted
      USE GLOBAL, ONLY: NODES, IBOUND, HNEW, AREA
      USE GWFRCHMODULE, ONLY: NRCHOP, RECH, IRCH, NIRCH, SELEV, ISELEV, GWDIS
      USE GSFprms2usg, ONLY: Gw_rejected_grav, Excess
      USE GWFUZFMODULE, ONLY: NUZF, UZIDX, landflag, uzfarea, gwdrate, rejrate, &
     &    uzetrate, gwet, ivertcon, celtop, celbot, watab, wcnew, thtr
      IMPLICIT NONE
! Functions
      INTRINSIC :: ABS, SNGL, DBLE, MAX, MIN
      EXTERNAL :: getStreamFlow, getPump
      EXTERNAL :: FIRST_ACTIVE_BELOW, realrech
! Local Variables
      INTEGER :: i, ihru, icell, ii, lake, node
      INTEGER :: nn, nact, iu, jcell, nstep
      REAL :: flux_change, harea, pct
      DOUBLE PRECISION :: modflow_in, modflow_out, area_fac
      DOUBLE PRECISION :: et_rate, thick, wc_mobile
      DOUBLE PRECISION :: area_mf, inches_on_lake
      DOUBLE PRECISION :: rechpot, rechact, rechrej, pe, hd
      REAL :: gwdisch_in, rej_in
      LOGICAL :: rch_ok, uzf_on
      INTEGER :: badcount, nnmax
      INTEGER :: nrchop_loc, nirch_loc, iselev_loc
!***********************************************************************
      gsfbudrun = 0

      badcount = 0
      rch_ok = .TRUE.
      uzf_on = UZF_active
      IF ( uzf_on ) Actet_gw = 0.0

!-----------------------------------------------------------------------
! Pointer-safety: NRCHOP, NIRCH, ISELEV are POINTER scalars in GWFRCHMODULE.
! Do not reference them unless ASSOCIATED.
!-----------------------------------------------------------------------
      IF (.NOT. ASSOCIATED(NRCHOP)) rch_ok = .FALSE.
      IF (.NOT. ASSOCIATED(NIRCH))  rch_ok = .FALSE.
      IF (.NOT. ASSOCIATED(ISELEV)) rch_ok = .FALSE.

      IF (rch_ok) THEN
        nrchop_loc = NRCHOP
        nirch_loc  = NIRCH
        iselev_loc = ISELEV
      ELSE
        nrchop_loc = 0
        nirch_loc  = 0
        iselev_loc = 0
      END IF

! Defensive checks on allocatables
      IF (.NOT. ALLOCATED(IRCH)) rch_ok = .FALSE.
      IF (.NOT. ALLOCATED(RECH)) rch_ok = .FALSE.
      IF (iselev_loc > 0 .AND. .NOT. ALLOCATED(GWDIS)) rch_ok = .FALSE.
      IF (iselev_loc > 0 .AND. .NOT. ALLOCATED(SELEV)) rch_ok = .FALSE.

      rchrej_by_node = 0.0D0
      gwdis_by_node  = 0.0D0

! ----------------------------------------------------------------------
! Build node-based arrays derived from RCH package arrays.
!   gwdis_by_node(node)  += GWDIS(nn) mapped by nact=IRCH(nn)
!   rchrej_by_node(node) += max(0, RECH(nn) - RECH_ACT(nn))
! ----------------------------------------------------------------------
      IF (rch_ok) THEN
        nnmax = MIN(nirch_loc, SIZE(IRCH), SIZE(RECH))
        IF (iselev_loc > 0) nnmax = MIN(nnmax, SIZE(GWDIS), SIZE(SELEV))

        DO nn = 1, nnmax
          nact = IRCH(nn)

          IF (nrchop_loc == 3 .AND. nact >= 1 .AND. nact <= NODES) THEN
            IF (IBOUND(nact) == 0) CALL FIRST_ACTIVE_BELOW(nact)
          END IF

          IF (nact < 1 .OR. nact > NODES) THEN
            badcount = badcount + 1
            CYCLE
          END IF

          rechpot = DBLE(RECH(nn))

          IF (iselev_loc > 0) THEN
            pe = DBLE(SELEV(nn))
            hd = HNEW(nact)
            CALL realrech(pe, rechpot, hd, rechact)
          ELSE
            rechact = rechpot
          END IF

          rechrej = MAX(0.0D0, rechpot - MAX(rechact, 0.0D0))
          rchrej_by_node(nact) = rchrej_by_node(nact) + rechrej

          IF (iselev_loc > 0) THEN
            gwdis_by_node(nact) = gwdis_by_node(nact) + DBLE(GWDIS(nn))
          END IF
        END DO
      END IF

! adjust gravity flow storage using last gw discharge and rejected
      area_fac = Cfs_conv*Active_area
      Basin_ssflow_cfs = Basin_ssflow*area_fac
      Basin_sroff_cfs = Basin_sroff*area_fac

      Gw2sm = 0.0
      Rej_recharge_hru = 0.0
!      Actet_gw = 0.0 ! not set, so only initialize above for now
      Fluxchange = 0.0D0

      DO ii = 1, Active_hrus
        i = Hru_route_order(ii)
        IF ( activeHru_inactiveCell(i) == 0 ) &
             Slow_stor(i) = 0.0 !don't reset Slow_stor if inactive cell and HRU active
      ENDDO

      Streamflow_sfr = 0.0 ! dimension nsegment
      Seepage_reach_sfr = 0.0 ! dimension nreach
      Seepage_segment_sfr = 0.0 ! dimension nsegment

      DO i = 1, Nhrucell
        ihru = Gvr_hru_id(i)
        icell = Gvr_cell_id(i)
!        if (i <= 5) print *, 'DEBUG BUDRUN HRUCELL: i=', i, ' ihru=', ihru, ' icell=', icell

!-----------------------------------------------------------------------
! KEY FIX: For GSFLOW-USG coupling, the cell id is already the MODFLOW node.
! Do NOT compute node from row/col. That caused the huge index crash.
! Add any excess infiltration to Rej_recharge_hru array
! rejected can be added now as water would not have been used for
! any other purpose, it was water that could have been sent to MODFLOW
!-----------------------------------------------------------------------
        node = icell
        IF (node < 1 .OR. node > NODES) CYCLE

        pct = SNGL( Gvr_hru_pct_adjusted(i) )

        IF ( Hrucheck(ihru)/=1 ) CYCLE

        area_mf = AREA(node)

        gwdisch_in = 0.0
        rej_in     = 0.0
        IF ( uzf_on ) THEN
          iu = 0
          IF ( ALLOCATED(UZIDX) ) iu = UZIDX(node)
          IF ( iu>0 ) THEN
            IF ( landflag(iu)==1 .AND. uzfarea(iu)>0.0D0 ) THEN
              ! Seepage back to the soil zone. Rejection is kept separate
              ! so it returns to gravity storage instead of Gw2sm_grav.
              gwdisch_in = SNGL( gwdrate(iu) / uzfarea(iu) * Mfl_to_inch_delt )
              rej_in = SNGL( rejrate(iu) / uzfarea(iu) * Mfl_to_inch_delt )
              et_rate = 0.0D0
              jcell = iu
              nstep = 0
              DO WHILE ( jcell>0 .AND. nstep<NUZF )
                et_rate = et_rate + uzetrate(jcell) + gwet(jcell)
                jcell = ivertcon(jcell)
                nstep = nstep + 1
              ENDDO
              Actet_gw(ihru) = Actet_gw(ihru) + &
     &            SNGL( et_rate / uzfarea(iu) * Mfl_to_inch_delt ) * pct
            ENDIF
          ENDIF
          IF ( ALLOCATED(Excess) ) THEN
            IF ( node>=1 .AND. node<=SIZE(Excess) ) &
     &          rej_in = rej_in + SNGL( Excess(node) * Mfl_to_inch )
          ENDIF
        ELSE IF (area_mf > 0.0D0) THEN
          ! gwdis_by_node is in L/T (from gwf2rch8u1.f) and already includes 
          ! both rejected recharge and seepage discharge rates.
          ! Total return flow (inches) = gwdis_by_node * DELT * Mfl_to_inch
          gwdisch_in = SNGL( gwdis_by_node(node) * Mfl_to_inch_delt )
          ! Rejected recharge part (inches)
          rej_in     = SNGL( (rchrej_by_node(node) / area_mf) * Mfl_to_inch_delt )
        END IF

! flux equals current minus last GW discharge used with soilzone, usually iteration before convergence
        flux_change = gwdisch_in - Gw2sm_grav(i) ! gw2sm_grav last set in gsflow_usg2prms with values last used by soilzone
        IF ( gw2dprst_swale_flag == ACTIVE ) flux_change = flux_change - Gw2dprst(ihru) ! Gw2dprst last set in gsflow_mf2prms with values last used by srunoff
        IF ( ABS(flux_change)<CLOSEZERO ) flux_change = 0.0 ! assume round-off error, so set to zero
        Fluxchange(i) = Fluxchange(i) + DBLE(flux_change)
        Gw_rejected_grav(i) = Gw_rejected_grav(i) + rej_in

        ! Seepage is returned through Gw2sm_grav. Rejected recharge is
        ! added to gravity storage below for both UZF and RCH.
        Gw2sm_grav(i) = gwdisch_in
        IF ( Have_swales == ACTIVE ) THEN
          IF ( gw2dprst_swale_flag == ACTIVE .AND. ihru == SWALE ) THEN
            Gw2dprst(i) = gwdisch_in
            Gw2sm_grav(i) = 0.0
          ENDIF
        ENDIF
        IF ( uzf_on .OR. (rch_ok .AND. iselev_loc>0) ) &
     &      Gravity_stor_res(i) = Gravity_stor_res(i) &
     &      + Gw_rejected_grav(i) + flux_change
      ENDDO

      DO i = 1, Nhrucell
        ihru = Gvr_hru_id(i)
        pct = SNGL( Gvr_hru_pct_adjusted(i) )
        Rej_recharge_hru(ihru) = Rej_recharge_hru(ihru) + Gw_rejected_grav(i)*pct
        Gw2sm(ihru) = Gw2sm(ihru) + Gw2sm_grav(i)*pct
        Slow_stor(ihru) = Slow_stor(ihru) + Gravity_stor_res(i)*pct
      ENDDO

      Basin_ssstor = 0.0D0
      Basin_gw2sm = 0.0D0
      Basin_szreject = 0.0D0
      Basin_lakeevap = 0.0D0
      Basin_actetgw = 0.0D0
      Basin_actet = 0.0D0
      Basin_slstor = 0.0D0
      Basin_fluxchange = 0.0D0

      DO ii = 1, Active_hrus
        i = Hru_route_order(ii)
        harea = Hru_area(i)
        IF ( Have_lakes==ACTIVE ) THEN
!-----------------------------------------------------------------------
! Get actual et from lakes
!-----------------------------------------------------------------------
          IF ( Hru_type(i)==2 ) THEN
            lake = Lake_hru_id(i)
            !EVAP in mfl3/dt   SURFA in MFL2/dt
            IF ( SURFA(lake)>DNEARZERO ) THEN
              inches_on_lake = EVAP(lake)/SURFA(lake)*Mfl_to_inch_delt                         !RGN 5/23/15 added *DELT for time units other than days.
              Hru_actet(i) = SNGL( inches_on_lake*SURFA(lake)*Mfl2_to_acre/Lake_area(lake) )
            ELSE
              Hru_actet(i) = 0.0
            ENDIF
            ! does not include any ET from UZF, i.e., dry areas in lake
            Actet_tot_gwsz(i) = Hru_actet(i)
            Basin_lakeevap = Basin_lakeevap + DBLE( Hru_actet(i)*harea )
            Basin_actet = Basin_actet + DBLE( Hru_actet(i)*harea )
            CYCLE
          ENDIF
        ENDIF

        Actet_tot_gwsz(i) = Hru_actet(i) + Actet_gw(i)
        !rsr, need to adjust hru_actet for UZF
        Hru_actet(i) = Actet_tot_gwsz(i)
        Basin_actet = Basin_actet + DBLE( Hru_actet(i)*harea )
        Basin_actetgw = Basin_actetgw + DBLE( Actet_gw(i)*harea )
        Basin_gw2sm = Basin_gw2sm + DBLE( Gw2sm(i)*harea )
        Ssres_stor(i) = Slow_stor(i) + Pref_flow_stor(i)
        Basin_ssstor = Basin_ssstor + DBLE( Ssres_stor(i)*harea )
        !if (Rej_recharge_hru(i) > 1.0e-5) then
        !   print *, 'DEBUG GW_REJECTED: i=', i, ' rej=', Rej_recharge_hru(i), ' harea=', harea
        !endif
        Basin_szreject = Basin_szreject + DBLE( Rej_recharge_hru(i)*harea )
        Basin_slstor = Basin_slstor + DBLE( Slow_stor(i)*harea )
        Basin_fluxchange = Basin_fluxchange + Fluxchange(i)*Hru_area_dble(i)
      ENDDO

      Basin_actet = Basin_actet*Basin_area_inv
      Basin_actetgw = Basin_actetgw*Basin_area_inv
      Basin_ssstor = Basin_ssstor*Basin_area_inv
      Basin_gw2sm = Basin_gw2sm*Basin_area_inv
      !print *, 'DEBUG BUDRUN SUM: Basin_szreject_sum=', Basin_szreject, ' area_inv=', Basin_area_inv
      Basin_szreject = Basin_szreject*Basin_area_inv
      !print *, 'DEBUG SZREJECT:', Basin_szreject
      Basin_lakeevap = Basin_lakeevap*Basin_area_inv
      Basin_slstor = Basin_slstor*Basin_area_inv
      Basin_fluxchange = Basin_fluxchange*Basin_area_inv

      IF ( Vbnm_index(1)==-1 ) CALL MODFLOW_VB_DECODE(Vbnm_index)
      Sat_dS = (VBVL(4,Vbnm_index(12)) - VBVL(3,Vbnm_index(12)))*DELT
      Sat_S = Sat_S + Sat_dS

      Unsat_S = 0.0D0
      IF ( uzf_on .AND. NUZF>0 ) THEN
        DO i = 1, NUZF
          thick = celtop(i) - MAX(celbot(i), watab(i))
          IF ( thick>0.0D0 ) THEN
            wc_mobile = wcnew(i) - thtr(i)
            IF ( wc_mobile>0.0D0 ) Unsat_S = Unsat_S + thick*wc_mobile*uzfarea(i)
          ENDIF
        ENDDO
      ENDIF

!  Stuff from MODFLOW

      modflow_in = 0.0D0
      Gw_bnd_in = 0.0D0
      Well_in = 0.0D0
      IF ( Vbnm_index(1)/=-1 ) THEN ! constant heads
        modflow_in = modflow_in + VBVL(3, Vbnm_index(1))
        Gw_bnd_in = Gw_bnd_in + VBVL(3, Vbnm_index(1))
      ENDIF

      IF ( Vbnm_index(3)/=-1 ) THEN ! head dep bounds
        modflow_in = modflow_in + VBVL(3, Vbnm_index(3))
        Gw_bnd_in = Gw_bnd_in + VBVL(3, Vbnm_index(3))
      ENDIF

      IF ( Vbnm_index(4)/=-1 ) THEN ! specified heads
        modflow_in = modflow_in + VBVL(3, Vbnm_index(4))
        Gw_bnd_in = Gw_bnd_in + VBVL(3, Vbnm_index(4))
      ENDIF

      IF ( Vbnm_index(5)/=-1 ) THEN ! wells
!        modflow_in = modflow_in + VBVL(3, Vbnm_index(5))
        Well_in = Well_in + VBVL(3, Vbnm_index(5))
      ENDIF

      IF ( Vbnm_index(14)/=-1 ) THEN ! multi node wells (MNW2)
!        modflow_in = modflow_in + VBVL(3, Vbnm_index(14))
        Well_in = Well_in + VBVL(3, Vbnm_index(14))
      ENDIF

      modflow_out = 0.0D0
      Gw_bnd_out = 0.0D0
      Well_out = 0.0D0
      IF ( Vbnm_index(1)/=-1 ) THEN ! constant heads
        modflow_out = modflow_out + VBVL(4, Vbnm_index(1))
        Gw_bnd_out = Gw_bnd_out + VBVL(4, Vbnm_index(1))
      ENDIF

      IF ( Vbnm_index(2)/=-1 ) THEN ! drains
        modflow_out = modflow_out + VBVL(4, Vbnm_index(2))
        Gw_bnd_out = Gw_bnd_out + VBVL(4, Vbnm_index(2))
      ENDIF

      IF ( Vbnm_index(3)/=-1 ) THEN ! head dep bounds
        modflow_out = modflow_out + VBVL(4, Vbnm_index(3))
        Gw_bnd_out = Gw_bnd_out + VBVL(4, Vbnm_index(3))
      ENDIF

      IF ( Vbnm_index(4)/=-1 ) THEN ! specified heads
        modflow_out = modflow_out + VBVL(4, Vbnm_index(4))
        Gw_bnd_out = Gw_bnd_out + VBVL(4, Vbnm_index(4))
      ENDIF

      IF ( Vbnm_index(5)/=-1 ) THEN ! wells
!        modflow_out = modflow_out + VBVL(4, Vbnm_index(5))
        Well_out = Well_out + VBVL(4, Vbnm_index(5))
      ENDIF

      IF ( Vbnm_index(14)/=-1 ) THEN ! multi node wells (MNW2)
!        modflow_out = modflow_out + VBVL(4, Vbnm_index(14))
        Well_out = Well_out + VBVL(4, Vbnm_index(14))
      ENDIF

      NetBoundaryFlow2Sat_Q = modflow_in - modflow_out

      CALL getStreamFlow()

      Basin_gwflow_cfs = StreamExchng2Sat_Q*Mfl3t_to_cfs

      CALL getPump()

      END FUNCTION gsfbudrun

!***********************************************************************
! Decode the MODFLOW VBNM array
!***********************************************************************
      SUBROUTINE MODFLOW_VB_DECODE(Vbnm_index)
      USE GWFBASMODULE, ONLY: VBNM, MSUM
      IMPLICIT NONE
! Arguments
      INTEGER :: Vbnm_index(14)
! Local Variables
      INTEGER :: i
!***********************************************************************
!  Stuff from MODFLOW
      DO i = 1, MSUM - 1
        IF ( VBNM(i)=='   CONSTANT HEAD' ) Vbnm_index(1) = i
        IF ( VBNM(i)=='          DRAINS' ) Vbnm_index(2) = i
        IF ( VBNM(i)==' HEAD DEP BOUNDS' ) Vbnm_index(3) = i
        IF ( VBNM(i)==' SPECIFIED FLOWS' ) Vbnm_index(4) = i
        IF ( VBNM(i)=='           WELLS' ) Vbnm_index(5) = i
        IF ( VBNM(i)=='             MNW' ) Vbnm_index(6) = i
        IF ( VBNM(i)=='        RECHARGE' ) Vbnm_index(7) = i
        IF ( VBNM(i)=='           GW ET' ) Vbnm_index(8) = i
        IF ( VBNM(i)==' SURFACE LEAKAGE' ) Vbnm_index(9) = i
        IF ( VBNM(i)=='  STREAM LEAKAGE' ) Vbnm_index(10) = i
        IF ( VBNM(i)=='   LAKE  SEEPAGE' ) Vbnm_index(11) = i
        IF ( VBNM(i)=='         STORAGE' ) Vbnm_index(12) = i
        IF ( VBNM(i)=='INTERBED STORAGE' ) Vbnm_index(13) = i
        IF ( VBNM(i)=='            MNW2' ) Vbnm_index(14) = i
      ENDDO

      END SUBROUTINE MODFLOW_VB_DECODE

!***********************************************************************
!***********************************************************************
      SUBROUTINE getStreamFlow()
      USE GSFBUDGET, ONLY: Reach_cfs, Reach_wse, StreamExchng2Sat_Q, &
     &    Stream_inflow, Streamflow_sfr, Seepage_reach_sfr, Seepage_segment_sfr
      USE GSFMODFLOW, ONLY: Mfl3t_to_cfs
      USE GWFSFRMODULE, ONLY: STRM, IOTSG, NSS, SGOTFLW, SFRRATOUT, &
     &    TOTSPFLOW, NSTRM, SFRRATIN, ISTRM
      USE PRMS_FLOWVARS, ONLY: Basin_cfs, Basin_cms, Basin_stflow_out
      USE PRMS_CONSTANTS, ONLY: CFS2CMS_CONV, ACTIVE
      USE PRMS_SET_TIME, ONLY: Cfs2inches
      IMPLICIT NONE
      INTRINSIC :: SNGL
! Local Variables
      INTEGER :: i, itemp, j, first_reach, nrch
      REAL :: Mfl3t_to_cfs_sngl
      DOUBLE PRECISION :: sfr_outflow
!***********************************************************************
      Mfl3t_to_cfs_sngl = SNGL(Mfl3t_to_cfs)

      DO i = 1, NSTRM
! Reach_cfs and reach_wse are not used except to be available for output
        Reach_cfs(i) = STRM(9, i)*Mfl3t_to_cfs_sngl
        Reach_wse(i) = STRM(15, i)
      ENDDO

! Total streamflow out of basin for all streams leaving model area.
! Total specified streamflow into model area.
      Basin_cfs = 0.0D0
      ! Basin_cfs already has PRMS Sroff + Ssflow + Gwflow from strmflow module
      ! We want to REPLACE it with SFR outflow if SFR is active, 
      ! We should add the groundwater component from SFR to it.
      ! Let's use a local variable to sum SFR outflow
      sfr_outflow = 0.0D0
      Stream_inflow = 0.0D0
      first_reach = 1
      DO i = 1, NSS
        itemp = 0
        IF ( IOTSG(i)==0 .and. itemp == 0 ) sfr_outflow = sfr_outflow + SGOTFLW(i)
        Streamflow_sfr(i) = SGOTFLW(i)*Mfl3t_to_cfs_sngl
        nrch = ISTRM(5, first_reach)
        DO j = first_reach, nrch + first_reach - 1
          Seepage_reach_sfr(i) = Seepage_reach_sfr(i) + STRM(11,j)*Mfl3t_to_cfs_sngl
        ENDDO
        Seepage_segment_sfr(i) = Seepage_reach_sfr(i)/FLOAT(nrch)
        first_reach = first_reach + nrch
      ENDDO

      Basin_cfs = sfr_outflow

      IF ( TOTSPFLOW<0.0 ) THEN
        Basin_cfs = Basin_cfs + TOTSPFLOW
      ELSE
        Stream_inflow = Stream_inflow + TOTSPFLOW
      END IF

      StreamExchng2Sat_Q = SFRRATIN - SFRRATOUT
      Basin_cfs = Basin_cfs*Mfl3t_to_cfs
      Basin_cms = Basin_cfs*CFS2CMS_CONV
      Basin_stflow_out = Basin_cfs*Cfs2inches

      END SUBROUTINE getStreamFlow

!***********************************************************************
!     READ AND PREPARE INFORMATION FOR STRESS PERIOD.
!***********************************************************************
      SUBROUTINE getPump()
      USE GSFBUDGET, ONLY: Total_pump, Total_pump_cfs, Vbnm_index
      USE GSFMODFLOW, ONLY: Mfl3t_to_cfs
      USE GWFBASMODULE, ONLY: VBVL
      IMPLICIT NONE

!***********************************************************************
      Total_pump = 0.0D0

      ! wells
      IF ( Vbnm_index(5)/=-1 ) Total_pump = Total_pump - VBVL(4, Vbnm_index(5))

      ! multi node wells (MNW2)
      IF ( Vbnm_index(14)/=-1 ) Total_pump = Total_pump - VBVL(4, Vbnm_index(14))

      ! wells
      IF ( Vbnm_index(5)/=-1 ) Total_pump = Total_pump + VBVL(3, Vbnm_index(5))

      ! multi node wells (MNW2)
      IF ( Vbnm_index(14)/=-1 ) Total_pump = Total_pump + VBVL(3, Vbnm_index(14))

      Total_pump_cfs = Total_pump * Mfl3t_to_cfs

      END SUBROUTINE getPump

!***********************************************************************
!     gsflow_budget_restart - write to or read from restart file
!***********************************************************************
      SUBROUTINE gsflow_budget_restart(In_out)
      USE PRMS_CONSTANTS, ONLY: SAVE_INIT, OFF
      USE PRMS_MODULE, ONLY: Restart_outunit, Restart_inunit, text_restart_flag
      use prms_utils, only: check_restart
      USE GSFBUDGET
      ! Argument
      INTEGER, INTENT(IN) :: In_out
      ! Local Variable
      CHARACTER(LEN=13) :: module_name
!***********************************************************************
    IF ( In_out==SAVE_INIT ) THEN
      IF ( text_restart_flag==OFF ) THEN
        WRITE ( Restart_outunit ) MODNAME
        WRITE ( Restart_outunit ) Total_pump, Total_pump_cfs, Unsat_S, Sat_S, &
                Sat_dS, StreamExchng2Sat_Q, Stream2Unsat_Q, Stream_inflow, &
                Basin_gw2sm, LakeExchng2Sat_Q, Lake2Unsat_Q
      ELSE
        WRITE ( Restart_outunit, * ) MODNAME
        WRITE ( Restart_outunit, * ) Total_pump, Total_pump_cfs, Unsat_S, Sat_S, &
                Sat_dS, StreamExchng2Sat_Q, Stream2Unsat_Q, Stream_inflow, &
                Basin_gw2sm, LakeExchng2Sat_Q, Lake2Unsat_Q
      ENDIF
    ELSE
      IF ( text_restart_flag==OFF ) THEN
        READ ( Restart_inunit ) module_name
        CALL check_restart(MODNAME, module_name)
        READ ( Restart_inunit ) Total_pump, Total_pump_cfs, Unsat_S, Sat_S, &
               Sat_dS, StreamExchng2Sat_Q, Stream2Unsat_Q, Stream_inflow, &
               Basin_gw2sm, LakeExchng2Sat_Q, Lake2Unsat_Q
      ELSE
        READ ( Restart_inunit, * ) module_name
        CALL check_restart(MODNAME, module_name)
        READ ( Restart_inunit, * ) Total_pump, Total_pump_cfs, Unsat_S, Sat_S, &
               Sat_dS, StreamExchng2Sat_Q, Stream2Unsat_Q, Stream_inflow, &
               Basin_gw2sm, LakeExchng2Sat_Q, Lake2Unsat_Q
      ENDIF
    ENDIF
    END SUBROUTINE gsflow_budget_restart
