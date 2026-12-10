!***********************************************************************
! Transfer MODFLOW-USG data to PRMS
!***********************************************************************
!     ******************************************************************
!     Mapping module to convert MODFLOW-USG to PRMS states for use by GSFLOW
!   Declared Parameters
!     gvr_hru_id, gvr_cell_id
!     ******************************************************************
      INTEGER FUNCTION GSFLOW_USG2PRMS()
      USE PRMS_CONSTANTS, ONLY: ACTIVE, RUN, DECL, INIT, SWALE
      USE PRMS_MODULE, ONLY: Process_flag, Nhrucell, Gvr_cell_id, Ngwcell, &
                             gw2dprst_swale_flag
      use prms_utils, only: print_module
      USE GSFMODFLOW, ONLY: Mfl_to_inch_delt
      USE GSFIUNIT, ONLY: RCH_active, UZF_active
      USE PRMS_SOILZONE, ONLY: Gvr_hru_id, Gw2sm_grav, Hrucheck
      USE PRMS_SRUNOFF, ONLY: Gw2dprst
      USE GWFRCHMODULE, ONLY: GWDIS, NIRCH, IRCH
      USE GWFUZFMODULE, ONLY: UZIDX, landflag, uzfarea, gwdrate
      USE GLOBAL, ONLY: HNEW, NODES
      IMPLICIT NONE
! Local Variables
      character(len=*), parameter :: MODDESC = 'GSFLOW USG to PRMS'
      CHARACTER(len=*), PARAMETER :: MODNAME = 'gsflow_usg2prms'
      CHARACTER(len=*), PARAMETER :: Version_gsflow_usg2prms = '2026-05-06'
!
      INTEGER :: i, node, NN, iu
      REAL :: rech_node, return_inches
      INTEGER, ALLOCATABLE, SAVE :: node_to_rch_nn(:)
!     ------------------------------------------------------------------
! ***Code below assumes 1-to-1 area intersection between HRU and USG cells***
!
      GSFLOW_USG2PRMS = 0

      IF ( Process_flag==RUN ) THEN

        DO i = 1, Nhrucell
          IF ( Hrucheck(Gvr_hru_id(i))==1 ) THEN
            node = Gvr_cell_id(i)
            IF ( node < 1 .OR. node > Ngwcell ) CYCLE

            IF ( RCH_active ) THEN
              IF ( .NOT.ALLOCATED(node_to_rch_nn) ) CYCLE
              NN = node_to_rch_nn(node)
              IF ( NN > 0 ) THEN
                rech_node = GWDIS(NN)
                ! GWDIS is groundwater seepage in L/T. Rejected recharge
                ! is returned to gravity storage by the GSFLOW budget.
                return_inches = rech_node * SNGL(Mfl_to_inch_delt)

                ! Seepage added to the soil zone on the next iteration.
                Gw2sm_grav(i) = return_inches
                IF ( gw2dprst_swale_flag == ACTIVE ) THEN
                  IF ( Gvr_hru_id(i) == SWALE ) THEN
                    Gw2dprst(i) = return_inches
                    Gw2sm_grav(i) = 0.0
                  ENDIF
                ENDIF
              ENDIF
            ELSE IF ( UZF_active ) THEN
              ! Groundwater discharge back to the soil zone. Rejected
              ! infiltration is returned later by the GSFLOW budget.
              Gw2sm_grav(i) = 0.0
              return_inches = 0.0
              IF ( node>=1 .AND. node<=NODES ) THEN
                iu = UZIDX(node)
                IF ( iu>0 ) THEN
                  IF ( landflag(iu)==1 .AND. uzfarea(iu)>0.0D0 ) THEN
                    return_inches = SNGL( gwdrate(iu) / uzfarea(iu) * Mfl_to_inch_delt )
                  ENDIF
                ENDIF
              ENDIF
              Gw2sm_grav(i) = return_inches
              IF ( gw2dprst_swale_flag == ACTIVE ) THEN
                IF ( Gvr_hru_id(i) == SWALE ) THEN
                  Gw2dprst(i) = return_inches
                  Gw2sm_grav(i) = 0.0
                ENDIF
              ENDIF
            ENDIF
          ENDIF
        ENDDO

      ELSEIF ( Process_flag==DECL ) THEN
        CALL print_module(MODDESC, MODNAME, Version_gsflow_usg2prms)

      ELSEIF ( Process_flag==INIT ) THEN
        IF ( .NOT.ALLOCATED(HNEW) ) THEN
          PRINT *, 'ERROR, HNEW not allocated in gsflow_usg2prms'
          GSFLOW_USG2PRMS = 1
          RETURN
        ENDIF

        IF ( RCH_active ) THEN
          ALLOCATE(node_to_rch_nn(Ngwcell))
          node_to_rch_nn = 0
          DO NN = 1, NIRCH
            node = IRCH(NN)
            IF ( node >= 1 .AND. node <= Ngwcell ) THEN
              node_to_rch_nn(node) = NN
            ENDIF
          ENDDO
        ENDIF

        !DO i = 1, Nhrucell
        !  node = Gvr_cell_id(i)
        !  ihru = Gvr_hru_id(i)
        !  IF ( ISELEV/=0 ) THEN
        !    ! check if recharge elevation is above head?
        !    ! RECH is usually not head dependent in this way, but SFR/LAK are.
        !  ENDIF
        !ENDDO

      ENDIF

      END FUNCTION GSFLOW_USG2PRMS
