!***********************************************************************
!     Route PRMS gravity flow to MODFLOW cells
!     GSFGRAVHEAD lives in gsfgravhead.f90 (compiled before soilzone).
!***********************************************************************
      MODULE GSFprms2usg
      IMPLICIT NONE
!   Module Variables
      character(len=*), parameter :: MODDESC = 'GSFLOW PRMS to USG'
      character(len=*), parameter :: MODNAME = 'gsflow_prms2usg'
      character(len=*), parameter :: Version_gsflow_prms2usg = '2026-05-06'
      REAL, PARAMETER :: SZ_CHK = 0.00001
      DOUBLE PRECISION, PARAMETER :: PCT_CHK = 0.000005D0
      ! Number of stream reaches in each stream segment
      INTEGER, SAVE, ALLOCATABLE :: Numreach_segment(:), node_gvr_id(:)
!      REAL, SAVE, ALLOCATABLE :: node_hru_id(:), Ibnd_gsf(:)
      DOUBLE PRECISION, SAVE :: Totalarea, Gwactive_inactive_area
      DOUBLE PRECISION, SAVE :: Basin_gw_upslope_to_MF
!   Declared Variables
      DOUBLE PRECISION, SAVE :: Basin_reach_latflow, Net_sz2gw
      REAL, SAVE, ALLOCATABLE :: Gw_rejected_grav(:)
      REAL, SAVE, ALLOCATABLE :: Cell_drain_rate(:)
      ! Infiltration (L/T) that was not passed to UZF after the VKS limit and binning.
      DOUBLE PRECISION, SAVE, ALLOCATABLE :: Excess(:)
      DOUBLE PRECISION, SAVE, ALLOCATABLE :: Segment_pct_area(:)
!   Declared Parameters
      REAL, SAVE, ALLOCATABLE :: Gvr_hru_pct(:)

      CONTAINS

!     ******************************************************************
!     Mapping module to convert PRMS & MODFLOW states for use by GSFLOW
!     NOTE: Assumes that the sm2gw_grav variable is in inches.
!           Produces cell_drain in MODFLOW units.
!     ******************************************************************
      INTEGER FUNCTION gsflow_prms2usg()
      USE PRMS_CONSTANTS, ONLY: RUN, DECL, INIT
      USE PRMS_MODULE, ONLY: Process_flag
!***********************************************************************
      gsflow_prms2usg = 0

      IF ( Process_flag==RUN ) THEN
        gsflow_prms2usg = prms2usgrun()
      ELSEIF ( Process_flag==DECL ) THEN
        gsflow_prms2usg = prms2usgdecl()
      ELSEIF ( Process_flag==INIT ) THEN
        gsflow_prms2usg = prms2usginit()
      ENDIF

      END FUNCTION gsflow_prms2usg

!***********************************************************************
!     prms2usgdecl - set up parameters
!   Declared Parameters
!     gvr_hru_id, gvr_cell_id, gvr_hru_pct
!     hru_area, mxsziter
!***********************************************************************
      INTEGER FUNCTION prms2usgdecl()
      use PRMS_MMFAPI, only: declvar_dble, declvar_real
      use PRMS_READ_PARAM_FILE, only: declparam
      USE PRMS_MODULE, ONLY: Nhrucell, Ngwcell, Nhru, Nsegment
      USE GSFGRAVHEAD, ONLY: Grav_uz_depth
      use prms_utils, only: print_module, read_error
!***********************************************************************
      prms2usgdecl = 0

      CALL print_module(MODDESC, MODNAME, Version_gsflow_prms2usg)

! Declared Variables
      CALL declvar_dble(MODNAME, 'net_sz2gw', 'one', 1, &
     &     'Net volumetric flow rate of gravity drainage from the soil zone to the unsaturated and saturated zones', &
     &     'L3/T', Net_sz2gw)

      ALLOCATE (Cell_drain_rate(Ngwcell))
      CALL declvar_real(MODNAME, 'cell_drain_rate', 'ngwcell', Ngwcell, &
     &     'Recharge rate for each cell', &
     &     'L/T', Cell_drain_rate)
      ALLOCATE ( Grav_uz_depth(Nhrucell) )
      Grav_uz_depth = 0.0
      ALLOCATE ( Excess(Ngwcell) )
      Excess = 0.0D0

      CALL declvar_dble(MODNAME, 'basin_reach_latflow', 'one', 1, &
     &     'Lateral flow into all reaches in basin', &
     &     'cfs', Basin_reach_latflow)

      ALLOCATE (Gw_rejected_grav(Nhrucell))
      CALL declvar_real(MODNAME, 'gw_rejected_grav', 'nhrucell', Nhrucell, &
     &   'Recharge rejected for each gravity-flow reservoir', &
     &   'inches', Gw_rejected_grav)

      !rsr, all reaches receive same precentage of flow to each segment
      if ( Nsegment>0 ) ALLOCATE (Segment_pct_area(Nsegment))
!      CALL declvar_dble(MODNAME, 'segment_pct_area', 'nsegment', Nsegment, &
!     &     'Proportion of each segment that contributes flow to a stream reach', &
!     &     'decimal fraction', Segment_pct_area)

      ! Allocate local arrays
      ALLOCATE ( node_gvr_id(Ngwcell) )
      !ALLOCATE ( Ibnd_gsf(Ngwcell), node_hru_id(Nhru) )
      node_gvr_id = 0

! Declared Parameters
        ! should be change code so that flow to each reach is computed, either based on a
        ! new parameter segment_reach_fraction or reach_carea or change cascade
        ! procedure to cascade flow to reaches instead of segments

      IF ( Nhru/=Nhrucell ) THEN
        ALLOCATE ( Gvr_hru_pct(Nhrucell) )
        IF ( declparam('prms2usg', 'gvr_hru_pct', 'nhrucell', 'real', &
     &       '0.0', '0.0', '1.0', &
     &       'Proportion of the HRU associated with each GVR', &
     &       'Proportion of the HRU area associated with each gravity reservoir', &
     &       'decimal fraction')/=0 ) RETURN
      ENDIF

      END FUNCTION prms2usgdecl

!***********************************************************************
!     prms2usginit - initialize mapping
!   Declared Parameters
!     gvr_hru_id, gvr_cell_id
!***********************************************************************
      INTEGER FUNCTION prms2usginit()
      USE PRMS_CONSTANTS, ONLY: DEBUG_less, ERROR_param, ACTIVE, OFF
      USE PRMS_MODULE, ONLY: Nhrucell, Nhru, Gvr_cell_id, Nsegment, Nlake, Print_debug, &
     &    Have_lakes, Hru_type, activeHru_inactiveCell_flag !, one_subbasin_flag, activeHru_inactiveCell
      use PRMS_READ_PARAM_FILE, only: getparam_real
      USE PRMS_SOILZONE, ONLY: Gvr_hru_id
      USE GSFIUNIT, ONLY: RCH_active, UZF_active
      USE GWFRCHMODULE, ONLY: NIRCH, IRCH
      USE GWFUZFMODULE, ONLY: UZIDX, landflag
      USE GLOBAL, ONLY: NODES
      USE GWFSFRMODULE, ONLY: ISEG, NSS
      USE GWFLAKMODULE, ONLY: NLAKES, IGSFLOWLAK
      !USE GSFMODFLOW, ONLY:  Cellarea
      USE PRMS_MODULE, ONLY: 
      USE PRMS_BASIN, ONLY: Active_hrus, Hru_route_order, Basin_area_inv, Hru_area_dble
      USE PRMS_SOILZONE, ONLY: Gvr_hru_id, Gvr_hru_pct_adjusted
      USE prms_utils, only: read_error
      INTRINSIC :: ABS, DBLE
! Local Variables
      INTEGER :: is, i, ii, ierr !, inactiveCell_count
      DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:) :: hru_pct, newpct
      DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:) :: temp_pct
      DOUBLE PRECISION :: pct
      INTEGER :: nn, ifound, node, n, iu
!      character(len=11) :: prms_unit
!      character(len=14) :: modflow_unit
!***********************************************************************
      prms2usginit = 0

      ierr = 0
      IF ( RCH_active .AND. UZF_active ) THEN
        PRINT *, 'ERROR, name file lists both RCH and UZF'
        ERROR STOP ERROR_param
      ELSE IF ( .NOT.RCH_active .AND. .NOT.UZF_active ) THEN
        PRINT *, 'ERROR, GSFLOW name file must include RCH or UZF'
        ERROR STOP ERROR_param
      ELSE IF ( UZF_active ) THEN
        PRINT *, 'GSFLOW gravity drainage is applied through UZF'
      ELSE
        PRINT *, 'GSFLOW gravity drainage is applied through RCH'
      ENDIF

      IF ( Have_lakes==ACTIVE ) THEN
        IGSFLOWLAK = 1
        IF ( Nlake/=NLAKES ) THEN
          PRINT *, 'ERROR, PRMS dimension nlake must equal Lake Package NLAKES'
          PRINT *, '       nlake=', Nlake, ' NLAKES=', NLAKES
          ierr = 1
        ENDIF
      ENDIF

      IF ( Nhru/=Nhrucell ) THEN
        IF ( getparam_real('prms2mf', 'gvr_hru_pct', Nhrucell, Gvr_hru_pct)/=0 ) CALL read_error(2, 'gvr_hru_pct')
      ENDIF

      IF ( Nsegment > 0 ) THEN
        IF ( Nsegment/=NSS ) THEN
          PRINT *, 'ERROR, nsegment must equal NSS', Nsegment, NSS
          ierr = 1
        ENDIF

        ALLOCATE ( Numreach_segment(Nsegment) )
        DO i = 1, Nsegment
          Numreach_segment(i) = ISEG(4, i)
          IF ( Numreach_segment(i)<1 ) THEN
            PRINT *, 'ERROR, no reaches associated with segment:', i
            ierr = 1
          ELSE
            Segment_pct_area(i) = 1.0D0 / DBLE( Numreach_segment(i) )
          ENDIF
        ENDDO
      ENDIF
      IF ( ierr==1 ) ERROR STOP ERROR_param

      Cell_drain_rate = 0.0 ! dimension ngwcell
      ierr = 0
      IF ( Nhru/=Nhrucell ) THEN
        ALLOCATE ( hru_pct(Nhru), newpct(Nhru), temp_pct(Nhrucell) )
        hru_pct = 0.0D0
        newpct = 0.0D0
      ENDIF
!      inactiveCell_count = 0
      IF ( activeHru_inactiveCell_flag == ACTIVE ) Gwactive_inactive_area = 0.0D0

      DO i = 1, Nhrucell
!        ihru = Gvr_hru_id(i)
        IF ( Nhru/=Nhrucell ) THEN
          temp_pct(i) = DBLE( Gvr_hru_pct(i) )
          is = Gvr_hru_id(i)
          hru_pct(is) = hru_pct(is) + temp_pct(i)
        ENDIF
! need to check for inactive HRU over active recharge node and active HRU over inactive node
        ifound = 0
        node = Gvr_cell_id(i)
!        IF ( Hru_type(ihru)==0 ) THEN
!          if node is active
!            IF ( one_subbasin_flag==0 ) THEN
!              IF ( Print_debug>DEBUG_less ) PRINT *, 'WARNING, HRU inactive & recharge, node:', node, ' HRU:', ihru
!            ELSE
!              set uzf node = 0
!              set  rechrage node for the layers = 0
!            ENDIF
!          ENDIF
!        ENDIF
!        recharge or underlying node is in active
!          IF ( Hru_type(ihru)/=0 ) THEN
!            PRINT *, 'WARNING, recharge node inactive, node:',node, ' HRU is active:', ihru
!            inactiveCell_count = inactiveCell_count + 1
!            IF ( activeHru_inactiveCell_flag == ACTIVE ) THEN
!              activeHru_inactiveCell(ihru) = ACTIVE
!              Gwactive_inactive_area = Gwactive_inactive_area + Cellarea(node)
!            ENDIF
!          ENDIF
!        ENDIF
        IF ( UZF_active ) THEN
          iu = 0
          IF ( node>=1 .AND. node<=NODES ) iu = UZIDX(node)
          IF ( iu>0 ) THEN
            IF ( landflag(iu)==1 ) THEN
              ifound = 1
              node_gvr_id(node) = i
            ENDIF
          ENDIF
          IF ( ifound==0 ) THEN
            PRINT *, 'ERROR, GVR is not a UZF land-surface cell, GVR:', i, ' cell:', node
            prms2usginit = 1
          ENDIF
        ELSE
          do nn = 1, NIRCH
          n = IRCH(nn)
          if ( n==node ) then
            ifound = 1
            node_gvr_id(node) = i
            exit
          endif
          enddo
          IF ( ifound==0 ) THEN
            PRINT *, 'ERROR, mapping GVR to MODFLOW cell, GVR:', i, ' cell:', node
            prms2usginit = 1
          ENDIF
        ENDIF
      ENDDO
!      IF ( inactiveCell_count == 0 ) THEN
!**          PRINT *, 'no activeHru_inactiveCell'
!        activeHru_inactiveCell_flag = OFF
!      ELSE
!        PRINT *, '*********'
!        PRINT *, 'Number of active HRUs over inactive MF nodes:', inactiveCell_count
!        PRINT *, 'Active/inactive GW area:', Gwactive_inactive_area
!      ENDIF

      IF ( Nhru/=Nhrucell ) THEN
! way to adjust gvr_hru_pct, rsr
        DO i = 1, Nhrucell
          is = Gvr_hru_id(i)
          temp_pct(i) = temp_pct(i) + temp_pct(i)*(1.0D0-hru_pct(is))/hru_pct(is)
          Gvr_hru_pct_adjusted(i) = temp_pct(i)
          newpct(is) = newpct(is) + temp_pct(i)
        ENDDO
      ELSE
        Gvr_hru_pct_adjusted = 1.0D0
      ENDIF

      Totalarea = 0.0D0
      DO ii = 1, Active_hrus
        i = Hru_route_order(ii)
        IF ( Nhru/=Nhrucell ) THEN
          pct = newpct(i)
          IF ( ABS(pct-1.0D0)>PCT_CHK ) PRINT *, 'Possible issue with GVR to HRU percentage, HRU:', i, pct
          IF ( pct<0.99D0 ) THEN
            ierr = 1
            PRINT *, 'ERROR, portion of HRU not included in mapping to cells', i, pct
          ELSEIF ( pct>1.00001D0 ) THEN
            IF ( pct>1.0001D0 ) THEN
              ierr = 1
              PRINT *, 'ERROR, extra portion of HRU included in mapping to cells', i, pct
            ENDIF
          ELSEIF ( pct<0.0D0 ) THEN
            PRINT *, 'ERROR, HRU to cell mapping is < 0.0', i, pct
            ierr = 1
          ELSEIF ( pct<PCT_CHK ) THEN
            IF ( Print_debug>DEBUG_less ) PRINT *, 'WARNING, active HRU is not mapped to any cell', i, pct
          ENDIF
          Totalarea = Totalarea + pct*Hru_area_dble(i)
        ELSE
          Totalarea = Totalarea + Hru_area_dble(i) ! gvr_hru_pct = 1.0
        ENDIF
        IF ( Hru_type(i)==2 ) THEN
          ! Lake package active if Have_lakes=ACTIVE
          IF ( Have_lakes==OFF ) THEN
            WRITE (*, 9001) i
            ierr = 1
! must separate condition as lake_hru_id not allocated if have_lakes=OFF
            ! rsr, need to check that lake_hru_id not 0
          ENDIF
        ENDIF
      ENDDO
      IF ( ierr==1 ) ERROR STOP ERROR_param

      Totalarea = Totalarea*Basin_area_inv
      IF ( Print_debug>DEBUG_less ) PRINT 9003, (Totalarea-1.0D0)*100.0D0

      IF ( Nhru/=Nhrucell ) DEALLOCATE ( hru_pct, newpct, temp_pct )

      IF ( Nhru/=Nhrucell ) DEALLOCATE ( Gvr_hru_pct )

 9001 FORMAT ('ERROR, HRU:', I7, ' is specified as a lake (hru_type=2) and lake_hru_id is specified as 0', /, &
     &        'The associated MODFLOW lake must be specified as the value of lake_hru_id for this HRU')
 9003 FORMAT (/, 'Percent difference between GVR mapping and active model domain:', D15.7)

      END FUNCTION prms2usginit

!***********************************************************************
!     prms2usgrun - Maps the PRMS results to MODFLOW cells
! NOTE:  This module assumes that the Sm2gw_grav variable is in inches.
!        It produces cell_drain in MODFLOW units.
!***********************************************************************
      INTEGER FUNCTION prms2usgrun()
      USE PRMS_CONSTANTS, ONLY: ACTIVE, OFF
      USE PRMS_MODULE, ONLY: Nhrucell, Gvr_cell_id, Have_lakes, Hru_type, activeHRU_inactiveCELL_flag, activeHru_inactiveCell
      USE GSFMODFLOW, ONLY: Acre_inches_to_mfl3, Mft_to_days
      USE GWFLAKMODULE, ONLY: RNF, EVAPLK, PRCPLK !, NLAKES
      USE PRMS_BASIN, ONLY: Active_hrus, Hru_route_order, Hru_area_dble, Lake_hru_id, Basin_area_inv !, Lake_area
      USE PRMS_CLIMATEVARS, ONLY: Hru_ppt
      USE PRMS_FLOWVARS, ONLY: Hru_actet
      USE PRMS_SRUNOFF, ONLY: Hortonian_lakes
      USE PRMS_SOILZONE, ONLY: Sm2gw_grav, Lakein_sz, Hrucheck, Gvr_hru_id !, Unused_potet, Gvr_hru_pct_adjusted
      USE PRMS_GWFLOW_INACTIVE_CELL, ONLY: Gw_upslope_to_MF
      USE GSFIUNIT, ONLY: RCH_active, UZF_active
      IMPLICIT NONE
! Local Variables
      INTEGER :: i, ii, ilake
      INTEGER :: j, node, ihru
!***********************************************************************
      prms2usgrun = 0

!-----------------------------------------------------------------------
! Add runoff to stream reaches
!-----------------------------------------------------------------------
      IF ( toStream()/=0 ) RETURN
!-----------------------------------------------------------------------
! Remove open dprst storage for irrigation
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
! Add runoff and precip to lakes
! Pass in hru_actet for the lake
!-----------------------------------------------------------------------
      IF ( Have_lakes==ACTIVE ) THEN
        RNF = 0.0
        PRCPLK = 0.0D0
        EVAPLK = 0.0D0
        DO ii = 1, Active_hrus
          j = Hru_route_order(ii)
          IF ( Hru_type(j)==2 ) THEN
            ilake = Lake_hru_id(j)
            RNF(ilake) = RNF(ilake) + SNGL( (Lakein_sz(j)+Hortonian_lakes(j)) &
     &                   *Hru_area_dble(j)*Acre_inches_to_mfl3*Mft_to_days )   !RGN 7/15/2015 added *Mft_to_days
            PRCPLK(ilake) = PRCPLK(ilake) + DBLE(Hru_ppt(j))*Acre_inches_to_mfl3*Mft_to_days*Hru_area_dble(j) !VOLUMES OF PRECIP
            EVAPLK(ilake) = EVAPLK(ilake) + DBLE(Hru_actet(j))*Acre_inches_to_mfl3*Mft_to_days*Hru_area_dble(j) !VOLUMES OF EVAP
          ENDIF
        ENDDO
      ENDIF

      Gw_rejected_grav = 0.0
      Basin_gw_upslope_to_MF = 0.0D0
      Cell_drain_rate = 0.0 ! should just be active cells

      Net_sz2gw = 0.0D0
      DO i = 1, Nhrucell
        ihru = Gvr_hru_id(i)
        IF ( Hrucheck(ihru)==0 ) CYCLE ! make sure to skip lake and inactive HRUs
        IF ( activeHRU_inactiveCELL_flag == ACTIVE ) THEN
          IF ( activeHRU_inactiveCELL(ihru) == OFF ) THEN
            IF ( Gw_upslope_to_MF(ihru) > 0.0D0 ) THEN
              Gw_rejected_grav(i) = Gw_upslope_to_MF(ihru)
              Basin_gw_upslope_to_MF = Basin_gw_upslope_to_MF * Hru_area_dble(ihru)
            ENDIF
          ELSEIF ( activeHRU_inactiveCELL(ihru) == ACTIVE ) THEN
            IF(Sm2gw_grav(ihru)>0.0) print *, 'Sm2gw_grav****', ihru, Sm2gw_grav(ihru)
            Sm2gw_grav(ihru) = 0.0
            CYCLE
          ENDIF
        ENDIF
        node = Gvr_cell_id(i)
        ! sm2gw_grav is in inches, convert to MODFLOW units if needed
        ! for now just pass directly, assuming MF also expects L/T
        Cell_drain_rate(node) = Cell_drain_rate(node) + Sm2gw_grav(i)
        ! Net_sz2gw is calculated in percolation() as volumetric flux
      ENDDO

      Basin_gw_upslope_to_MF = Basin_gw_upslope_to_MF * Basin_area_inv

      IF ( RCH_active .OR. UZF_active ) CALL set_soil_head()
      IF ( RCH_active ) THEN
        CALL percolation()
      ELSE IF ( UZF_active ) THEN
        CALL uzf_percolation()
      ENDIF

      END FUNCTION prms2usgrun

!***********************************************************************
!***********************************************************************
      INTEGER FUNCTION toStream()
      USE GSFMODFLOW, ONLY: Sfr_conv
      USE GWFSFRMODULE, ONLY: STRM
      USE PRMS_MODULE, ONLY: Nsegment
      USE PRMS_FLOWVARS, ONLY: Strm_seg_in
      IMPLICIT NONE
      INTRINSIC :: SNGL
! Local Variables
      INTEGER :: j, k, iseg
!     INTEGER :: num_rch
      DOUBLE PRECISION :: latflow
!***********************************************************************
      toStream = 1

      Basin_reach_latflow = 0.0D0
      k = 0
      DO iseg = 1, Nsegment
        latflow = Strm_seg_in(iseg)*Segment_pct_area(iseg)
        DO j = 1, Numreach_segment(iseg)
          k = k + 1
!-----------------------------------------------------------------------
! latflow is in cfs
! convert the gain to the SFR reach to correct units
!-----------------------------------------------------------------------
          STRM(12, k) = SNGL( latflow*Sfr_conv )
          Basin_reach_latflow = Basin_reach_latflow + latflow
        ENDDO
      ENDDO

      toStream = 0

      END FUNCTION toStream

!***********************************************************************
!     percolation - apply drainage to modflow cells
!***********************************************************************
      SUBROUTINE percolation()
      USE GLOBAL, ONLY: AREA
      USE GWFRCHMODULE, ONLY: RECH, NIRCH, IRCH
      USE GSFMODFLOW, ONLY: Mfl_to_inch
      IMPLICIT NONE
      INTEGER :: nn, node
!***********************************************************************
      RECH = 0.0
      DO NN = 1, NIRCH
        node = IRCH(NN)
        IF ( Cell_drain_rate(node)>0.0 ) THEN
            RECH(NN) = (DBLE(Cell_drain_rate(node)) / Mfl_to_inch) * AREA(node)
            Net_sz2gw = Net_sz2gw + DBLE(RECH(NN))
        ENDIF
      ENDDO

      END SUBROUTINE percolation

!***********************************************************************
!     set_soil_head - lagged gravity depth on each groundwater node
!     Grav_uz_depth is inches and already includes the previous
!     iteration's groundwater discharge. The result is a length added
!     to the land-surface elevation by RCH and UZF seepage.
!***********************************************************************
      SUBROUTINE set_soil_head()
      USE GLOBAL, ONLY: NODES
      USE GSFMODFLOW, ONLY: Mfl_to_inch
      USE GSFGRAVHEAD, ONLY: Grav_uz_depth, Soil_head_depth
      USE PRMS_MODULE, ONLY: Nhrucell, Gvr_cell_id, Gvr_cell_pct
      IMPLICIT NONE
      INTEGER :: i, node
      DOUBLE PRECISION :: pct
      DOUBLE PRECISION, ALLOCATABLE :: wgt(:)
!***********************************************************************
      IF ( NODES<1 ) RETURN
      IF ( .NOT.ALLOCATED(Soil_head_depth) ) ALLOCATE ( Soil_head_depth(NODES) )
      Soil_head_depth = 0.0D0
      IF ( .NOT.ALLOCATED(Grav_uz_depth) ) RETURN
      ALLOCATE ( wgt(NODES) )
      wgt = 0.0D0
      DO i = 1, Nhrucell
        IF ( Grav_uz_depth(i)<=0.0 ) CYCLE
        node = Gvr_cell_id(i)
        IF ( node<1 .OR. node>NODES ) CYCLE
        pct = DBLE( Gvr_cell_pct(i) )
        IF ( pct<=0.0D0 ) CYCLE
        Soil_head_depth(node) = Soil_head_depth(node) + DBLE(Grav_uz_depth(i))*pct
        wgt(node) = wgt(node) + pct
      ENDDO
      DO node = 1, NODES
        IF ( wgt(node)>0.0D0 ) Soil_head_depth(node) = &
     &      (Soil_head_depth(node)/wgt(node)) / Mfl_to_inch
      ENDDO
      END SUBROUTINE set_soil_head

!***********************************************************************
!     uzf_percolation - bin gravity drainage onto UZF land cells
!     Cell_drain_rate is inches. UZF sinf is L/T, using the same
!     inches-to-length conversion as the RCH path.
!***********************************************************************
      SUBROUTINE uzf_percolation()
      USE GLOBAL, ONLY: HNEW, NODES
      USE GSFMODFLOW, ONLY: Mfl_to_inch
      USE GWFUZFMODULE, ONLY: NUZF, UZIDX, landflag, vks, sinf, uzfarea, &
     &    celtop, ISOLVE, setdatafinf, bin_finf, pet, petmax, IETFLG
      USE PRMS_MODULE, ONLY: Nhrucell, Gvr_cell_id, Ngwcell
      USE PRMS_SOILZONE, ONLY: Unused_potet, Gvr_hru_id, Gvr_hru_pct_adjusted, Hrucheck
      IMPLICIT NONE
      INTEGER :: i, ii, node, iu, ihru
      DOUBLE PRECISION :: finfprms, finf_temp, pct
!***********************************************************************
      Excess = 0.0D0
      DO i = 1, NUZF
        IF ( landflag(i)==1 ) THEN
          sinf(i) = 0.0D0
          IF ( IETFLG>0 ) THEN
            pet(i) = 0.0D0
            petmax(i) = 0.0D0
          ENDIF
        ENDIF
      ENDDO

      DO node = 1, Ngwcell
        IF ( Cell_drain_rate(node)<=0.0 ) CYCLE
        IF ( node<1 .OR. node>NODES ) CYCLE
        finfprms = DBLE(Cell_drain_rate(node)) / Mfl_to_inch
        iu = UZIDX(node)
        IF ( iu<1 ) THEN
          Excess(node) = finfprms
          CYCLE
        ENDIF
        IF ( landflag(iu)/=1 ) THEN
          Excess(node) = finfprms
          CYCLE
        ENDIF
        finf_temp = bin_finf(finfprms, vks(iu), HNEW(node), celtop(iu))
        Excess(node) = finfprms - finf_temp
        sinf(iu) = finf_temp
        Net_sz2gw = Net_sz2gw + finf_temp*uzfarea(iu)
      ENDDO

      IF ( IETFLG>0 ) THEN
        DO i = 1, Nhrucell
          ihru = Gvr_hru_id(i)
          IF ( Hrucheck(ihru)/=1 ) CYCLE
          IF ( Unused_potet(ihru)<=0.0 ) CYCLE
          node = Gvr_cell_id(i)
          IF ( node<1 .OR. node>NODES ) CYCLE
          iu = UZIDX(node)
          IF ( iu<1 ) CYCLE
          IF ( landflag(iu)/=1 ) CYCLE
          pct = Gvr_hru_pct_adjusted(i)
          petmax(iu) = petmax(iu) + DBLE(Unused_potet(ihru))/Mfl_to_inch
          pet(iu) = petmax(iu)
          Unused_potet(ihru) = Unused_potet(ihru) - Unused_potet(ihru)*SNGL(pct)
          IF ( Unused_potet(ihru)<0.0 ) Unused_potet(ihru) = 0.0
        ENDDO
      ENDIF

      DO ii = 1, NUZF
        i = ISOLVE(ii)
        CALL setdatafinf(i, sinf(i))
      ENDDO

      END SUBROUTINE uzf_percolation

!***********************************************************************
! unsatisfied potential evapotranspiration
!***********************************************************************
      SUBROUTINE unsatisfied_ets()
!      USE PRMS_MODULE, ONLY: Unused_potet
!      USE GSFMODFLOW, ONLY: ETSR
!      USE GLOBAL, ONLY: AREA
!      IMPLICIT NONE
!      INTEGER :: node, ihru
!***********************************************************************
!      DO node = 1, Ngwcell
!        ihru = node_hru_id(node)
!        IF ( Unused_potet(ihru)>0.0 ) THEN
!            ETSR(node) = Unused_potet(ihru) * AREA(node)
!            Unused_potet(ihru) = 0.0
!        ENDIF
!      ENDDO
!
      END SUBROUTINE unsatisfied_ets

      END MODULE GSFprms2usg
