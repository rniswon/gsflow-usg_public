C
C
!***********************************************************************
!     GSFLOW module that replaces mfusg.f
!***********************************************************************
 
C     ******************************************************************
C     MAIN CODE FOR MODFLOW USG-TRANSPORT within GSFLOW
!rgn------NEW VERSION NUMBER 1.2.0, 03/01/2020
!rsr------MODIFIED for use in GSFLOW
!rsr------MODIFIED for use wit GSFLOW-USG, 09/01/2025
C     ******************************************************************

!***********************************************************************
!     MFUSG_INIT - Initialize MODFLOW module - get parameter values
!***********************************************************************
      SUBROUTINE MFUSG_INIT()
!     ------------------------------------------------------------------
C        SPECIFICATIONS:
C     ------------------------------------------------------------------
      USE GSFMODFLOW
      USE GSFIUNIT
      USE PRMS_CONSTANTS, ONLY: ACTIVE, OFF, MODFLOW, GSFLOW,
     &    DEBUG_minimum, DEBUG_less, ERROR_modflow, READ_INIT
      USE PRMS_MODULE, ONLY: Mxsziter, EQULS, Init_vars_from_file,
     &    Have_lakes, NLAKES_MF, Model,
     &    GSFLOW_flag, Print_debug, Ngwcell
      use prms_utils, only: error_stop, numchars, print_module
C1------USE package modules.
      USE GLOBAL
      USE GWFBASMODULE
      USE GWFLAKMODULE, ONLY: NLAKES
      USE SMSMODULE, ONLY: MXITER
      IMPLICIT NONE
      INTEGER :: I
      INCLUDE 'openspec.inc'
! Functions
      INTRINSIC :: DBLE
      external :: GETNAMFIL, gsflow_modflow_restart
      external :: set_node_values, SETMFTIME !, set_cell_values
      external :: SET_STRESS_DATES
      external :: SETCONVFACTORS, USTOP, CHECK_IUNIT
! Local Variables
      INTEGER :: MAXUNIT, NC
C
      CHARACTER*80 HEADNG(2)
      CHARACTER*400 FNAME
C
      CHARACTER*4 CUNIT(NIUNIT)
      DATA CUNIT/'BCF6', 'WEL ', 'DRN ', 'RIV ', 'EVT ', 'EVS ', 'GHB ',  !  7  et time series is now EVS as ETS is for segmented ET
     &           'RCH ', 'RTS ', 'TIB ', 'DPF ', 'OC  ', 'SMS ', 'PCB ',  ! 14
     &           'BCT ', 'FHB ', 'RES ', 'STR ', 'ibs ', 'CHD ', 'HFB6',  ! 21
     &           'LAK ', 'LPF ', 'DIS ', 'DISU', 'PVAL', 'SGB ', 'HOB ',  ! 28
     &           'CLN ', 'DPT ', 'ZONE', 'MULT', 'DROB', 'RVOB', 'GBOB',  ! 35
     &           'GNC ', 'DDF ', 'CHOB', 'ETS ', 'DRT ', 'QRT ', 'gmg ',  ! 42
     &           'hyd ', 'SFR ', 'MDT ', 'GAGE', 'LVDA', 'SYF ', 'lmt6',  ! 49
     &           'mnw1', 'MNW2', 'MNWI', 'KDEP', 'SUB ', 'UZF ', 'gwm ',  ! 56
     &           'swt ', 'PATH', 'PTH ', '    ', 'fmp ', 'upw ', 'nwt ',  ! 63
     &           'TVM ', 'swi2', 'ag  ', '    ', 'IWRT', 'IRED', '    ',  ! 70
     &           'swr ', '    ', '    ', 'STOB', 'GWT ', 'PCG ', '    ',  ! 77
     &           '    ',  22*'    '/                                      ! 78-100
C     ------------------------------------------------------------------
C
C2------DEFINE CONSTANTS.
      IOUTS = 432
      NSOL=1
      Stopcount = 0
      INUNIT = 10001
      NCVGERR=0
      ICNVG=1
      AGCONVERGE=1
      STOPER = 0.0
      KSTP = 0
      KPER = 1
      KKPER = KPER
C
C3------GET THE NAME OF THE NAME FILE
      CALL GETNAMFIL(FNAME)
      MAXUNIT= INUNIT
C
C4------OPEN NAME FILE.
      NC = numchars(FNAME)
      OPEN (UNIT=INUNIT,FILE=FNAME(1:NC),STATUS='OLD',ACTION=ACTION(1))
      WRITE(*,490)' Using NAME file: ',FNAME(1:NC)
  490 FORMAT(A,A)
C
C5------Get current date and time, assign to IBDT, and write to screen
      CALL DATE_AND_TIME(VALUES=IBDT)
      IF ( Model==MODFLOW )
     &     WRITE(*,2) (IBDT(I),I=1,3),(IBDT(I),I=5,7)
    2 FORMAT(' Run start date and time (yyyy/mm/dd hh:mm:ss): ',
     &       I0,'/',I2.2,'/',I2.2,I3,2(':',I2.2),/)
C
C6------ALLOCATE AND READ (AR) PROCEDURE
C6A-----READ AND PREPARE BASIC ARRAYS AND DISCRETIZE DOMAIN FOR ALL PROCESSES
!!rsr, caution indeces in CUNIT array hard coded, CHECK_IUNIT sets variables based on
!!     current CUNIT for unit numbers (integer) and if a package is active (logical)
!!     for consistency between USG and MF-nwt
       ! 24 = DIS, 31 = ZONE, 32 = MULT, 12 = OC, 26 = PVAL
       ! 29 = Name File, 27 = SGB, 30 = DPT, 36 = GNC
      CALL GLO2BAS8AR(INUNIT,CUNIT,VERSION,24,31,32,MAXUNIT,12,
     1                HEADNG,26,MFVNAM,29,27,30,36)
      IF ( Model==GSFLOW ) THEN
        Ngwcell = NODES
        ALLOCATE ( Cellarea(Ngwcell) )
        DO i = 1, Ngwcell
          Cellarea(i) = SNGL(AREA(i))
        ENDDO
      ENDIF

      CALL CHECK_IUNIT(NIUNIT,IUNIT)

      Have_lakes = OFF
      IF ( LAKE_active ) Have_lakes = ACTIVE

C--------DM: Allow TVM to copy PGF array prior to multiplication with conductance terms
      IF(TVM_active) CALL TVMU2ARPRE
C6B-----READ AND PREPARE BCF AND LPF PROPERTIES AND FILL PGF ARRAY
      IF(BCF_active.OR.LPF_active) THEN
          CALL GWF2BCFU1AR(BCF_unit,LAKE_unit,LPF_unit,TVM_unit)
          IF( LPF_active ) BCF_active = LPF_active
      END IF
C6D-------READ AND PREPARE IMMOBILE DOMAIN PROPERTIES, IBOUND AND STARTING HEAD 
      IF(DPF_active)CALL GWF2DPFU1AR(DPF_unit)
C6C-------READ AND PREPARE CLN PROPERTIES, KADI, IBOUND AND STARTING HEAD 
C6C-------AND FILL PGF ARRAY WITH CONSTANT TERMS FOR CLN DOMAIN     
      IF(CLN_active) CALL CLN2BAS1AR           
C
C--------------------------------------------------------------      
C-------TRANSPORT INPUT
      IF(BCT_active) CALL GWT2BCT1AR(BCT_unit,DPT_unit)
      IF(PCB_active) CALL GWT2PCB1AR(PCB_unit)
      IF(DPT_active) CALL GWT2DPTU1AR(DPT_unit,NPER)
      IF(MDT_active) CALL GWT2MDTU1AR(MDT_unit,NPER)
C--------------------------------------------------------------  
C-------DENSITY DRIVEN FLOW      
      IF(DDF_active) CALL DDF1AR(DDF_unit)
C      
C6E-------BOUNDARY CONDITIONS INPUT
      IF(WELL_active) CALL GWF2WEL7U1AR(WELL_unit)
      IF(SGB_active) CALL GLO2SGBU1AR(SGB_unit)
      IF(DRN_active) CALL GWF2DRN7U1AR(DRN_unit)
      IF(RIV_active) CALL GWF2RIV7U1AR(RIV_unit)
      IF(EVT_active) CALL GWF2EVT8U1AR(EVT_unit,BCT_unit)
      IF(GHB_active) CALL GWF2GHB7U1AR(GHB_unit)
      IF(RCH_active) CALL GWF2RCH8U1AR(RCH_unit,BCT_unit)
      IF(FHB_active) CALL GWF2FHB7U1AR(FHB_unit)
!      IF(RES_active) CALL GWF2RES7U1AR(RES_unit)
      IF(STR_active) CALL GWF2STR7U1AR(STR_unit)
      IF(CHD_active) CALL GWF2CHD7U1AR(CHD_unit)
      IF(HFB_active) CALL GWF2HFB7U1AR(HFB_unit)
      IF(SFR_active) CALL GWF2SFR7U1AR(SFR_unit,BCF_unit,LPF_unit,
     1                           GWT_unit,NSOL,IOUTS)
      IF(UZF_active) CALL GWF2UZF1AR(UZF_unit)
      IF(LAKE_active .OR. SFR_active) THEN
        CALL GWF2LAK7U1AR(LAKE_unit,SFR_unit,GWT_unit,NSOL)
        NLAKES_MF = NLAKES
      ENDIF
      !Ag_package = OFF
      !IF(AG_active) THEN
      !  IF ( GSFLOW_flag==ACTIVE ) Ag_package = ACTIVE
      !  CALL GWF2AG7AR(Ag_unit, SFR_unit,IUNIT(63))
      !ENDIF
CSP      IF(IDEALLOC_LPF.EQ.2) CALL GWF2LPFU1DA
        IDEALLOC_LPF = 1
      IF(GAGE_active) CALL GWF2GAG7U1AR(GAGE_unit,SFR_unit,LAKE_unit)
      IF(ETS_active) CALL GWF2ETS8U1AR(ETS_unit,BCT_unit)
      IF(DRT_active) CALL GWF2DRT8U1AR(DRT_unit)
      IF(QRT_active) CALL GWF2QRT8U1AR(QRT_unit)
      IF(SUB_active) CALL GWF2SUB7U1AR(SUB_unit)
C--------DM: Init TVM package
      IF(TVM_active) CALL TVMU2AR(TVM_unit,LPF_unit,SFR_unit,
     1                            DPF_unit,BCT_unit)
C--------END DM
C---------------------------------------------------------------------------
C6F----- SOLVER INPUT
      IF(SMS_active) THEN
        CALL SMS7U1AR(SMS_unit,TIB_unit)
      ELSE
        CALL USTOP(
     1    'Error.  Sparse Matrix Solver (SMS) Package is required.')
      ENDIF
C6G-------IAG IS NOT NEEDED FURTHER SO DEALLOCATE
      IF(INCLN.NE.0.OR.INGNC.NE.0.OR.INGNC2.NE.0.OR.INGNCn.NE.0) THEN
        DEALLOCATE(IAG) 
      ENDIF     
csp------may need iag for writing only GW fluxes and in original ia formats
C
!      IF(PCG_active) CALL PCG7AR(PCG_unit,MXITER)
!      IF(MNW2_active) CALL GWF2MNW27AR(MNW2_unit)
!      IF(MNWI_active) CALL GWF2MNW2I7AR(MNWI_unit,MNW2_unit)
C
C7------SIMULATE EACH STRESS PERIOD.
      CALL print_module(MODDESC, MODNAME, Version_gsflow_usg)
      IF ( Print_debug>DEBUG_minimum )
     &     PRINT '(A,/A,/A)', EQULS(:62), 'MODFLOW Packages', EQULS(:62)
!      CALL print_module(MODDESC_UZF, MODNAME_UZF, Version_uzf)
      IF ( SFR_active ) CALL print_module(MODDESC_SFR, MODNAME_SFR,
     &                                    Version_sfr)
      IF ( Have_lakes==ACTIVE )
     &     CALL print_module(MODDESC_LAK, MODNAME_LAK, Version_lak)
!      IF ( Ag_package==ACTIVE )
!     &     CALL print_module(MODDESC_AG, MODNAME_AG, Version_ag)
      IF ( Print_debug>DEBUG_minimum ) PRINT '(A,/)', EQULS(:62)

      IF ( PCG_active ) solver = 'PCG'
      IF ( SMS_active ) solver = 'SMS'
      IF ( Print_debug>DEBUG_less ) THEN
        PRINT '(A,/)', EQULS(:62)
        WRITE(*,490)'Using NAME file: ', FNAME(1:NC)
        PRINT 14, solver
      ENDIF
   14 FORMAT (/, 'Using Solver Package: ', A)

      IF ( Model==MODFLOW ) RETURN

      Sziters = 0
      Convfail_cnt = 0
      Max_iters = 0
      Max_sziters = 0
      Iterations = 0
      Mfiter_cnt = 0
      Iter_cnt = 0
      CALL SETMFTIME()
      IF ( GSFLOW_flag==ACTIVE ) THEN
        !IF(UZF_active) IGSFLOW = 1
        !CALL set_cell_values()
         IF ( Init_vars_from_file>0 )
     &       CALL gsflow_modflow_restart(READ_INIT)
        !CALL check_gvr_cell_pct()
        ! make the default number of soilzone iterations equal to the
        ! maximum MF iterations, which is a good practice using NWT and cells=nhru
        IF ( Mxsziter<1 ) THEN
          print '(/,A)',
     &          'WARNING, mxsziter not specified, substituting MXITER'
          Mxsziter = MXITER
        ENDIF
      ENDIF
C
C  Observation allocate and read    rgn 5/4/2018 MOVED IN ORDER TO SKIP STEPS FOR OBS PACKAGES
CSP    CALL OBS2BAS7U1AR(HOB_unit)
CSP    IF(DROB_active) CALL OBS2DRN7U1AR(DROB_unit,DRN_unit)
CSP    IF(RVOB_active) CALL OBS2RIV7U1AR(RVOB_unit,RIV_unit)
CSP    IF(GBOB_active) CALL OBS2GHB7U1AR(GBOB_unit,GHB_unit)
CSP    IF(STOB_active) CALL OBS2STR7U1AR(STOB_unit,STR_unit)
CSP    IF(CHOB_active) CALL OBS2CHD7U1AR(CHOB_unit)
C
      ! run SS if needed, read to current stress period, read restart if needed
      CALL SET_STRESS_DATES()
      Delt_save = DELT
      IF ( ISSFLG(1).EQ.0 ) Delt_save = 1.0D0/Mft_to_days
      CALL SETCONVFACTORS()
C
      KKPER = KPER
C
      END SUBROUTINE MFUSG_INIT

!***********************************************************************
!     MFUSG_RUN = ADVANCE TIME AND RUN THE MODFLOW SOLVER ROUTINE
!***********************************************************************
      SUBROUTINE MFUSG_RUN()
C
!     ------------------------------------------------------------------
!        SPECIFICATIONS:
!     ------------------------------------------------------------------
      USE GSFIUNIT
      USE GSFprms2usg, ONLY: gsflow_prms2usg
      USE prms_utils, only: error_stop
      USE PRMS_CONSTANTS, ONLY: DEBUG_less, MODFLOW, ACTIVE, OFF,
     +    ERROR_time, ERROR_modflow, GSFLOW, CANOPY
      USE PRMS_MODULE, ONLY: KKITER, Timestep, snow_flag, 
     +    Init_vars_from_file, Mxsziter, Glacier_flag, AG_flag, 
     +    PRMS_land_iteration_flag, activeHRU_inactiveCELL_flag, 
     +    Model, GSFLOW_flag, Print_debug, canopy_flag, 
     +    NOWYEAR, NOWMONTH, NOWDAY
      USE GSFMODFLOW, ONLY: Steady_state, Kkper_new, Kper, 
     +    MODFLOW_skip_stress, Delt_save, KKPER, KSTP, KKSTP, Gsflag,
     +    Szcheck, Sziters, ITREAL2, Itreal, Convfail_cnt, ICNVG,
     +    Iter_cnt, Max_sziters, Mfiter_cnt, Iterations, Max_iters,
     +    ITDIM, Maxgziter, NCVGERR, NSOL, Stopcount, IDOFLOW, STOPER
      USE GLOBAL, ONLY: ISSFLG, IUIHM, ITRNSP,
     +    IOUT, INGNCn, NJA,
     +    AMAT, FLOWJA, NSTP
      USE GWFBASMODULE, ONLY: IFAST, IFASTH, IFASTC, IUGBOOT, IATS, 
     +    DELT, MSUM, IFLUSHS, CFLUSH, IFRCNVG
      USE GWFRCHMODULE, ONLY: NRCHOP
      USE GWFLAKMODULE, ONLY: NLAKESAR
      USE GWFEVTMODULE, ONLY: NEVTOP
      USE GWFETSMODULE, ONLY: NETSOP
      USE SMSMODULE, ONLY: AMATFL, IBFLAG, MXITER
      USE GSFIUNIT
      USE PCGUMODULE
C     ************************************************************************
      IMPLICIT NONE
!     ------------------------------------------------------------------
      INCLUDE 'openspec.inc'
! FUNCTIONS AND SUBROUTINES
      INTEGER, EXTERNAL :: soilzone, soilzone_ag
      INTEGER, EXTERNAL :: srunoff, intcp, snowcomp, glacr
      INTEGER, EXTERNAL :: GSFLOW_USG2PRMS, gsfclean
      EXTERNAL :: gwflow_inactive_cell
      integer, external :: GET_KPER
      EXTERNAL :: READ_STRESS
      INTRINSIC :: MIN
! Local Variables
      INTEGER :: retval, KITER, iss, II, J, I, iii
      INTEGER :: itimestep, ISTOP, ISTRFIN, ISTRFINKP
      REAL :: BUDPERC
C     ************************************************************************
!     Model (0=GSFLOW; 1=PRMS = 1; 2=MODFLOW)
C
C7------SIMULATE EACH STRESS PERIOD.
      gsflag = OFF
      IF ( GSFLOW_flag==ACTIVE ) THEN
        IF ( Steady_state.EQ.1 ) THEN
          Kkper_new = 1
        ELSE
          Kkper_new = GET_KPER()
        ENDIF

        IF ( Kkper_new.NE.KKPER ) THEN
          KPER = Kkper_new
          KKPER = Kkper_new
          IF ( Init_vars_from_file>0 ) THEN
            IF ( KPER>Modflow_skip_stress+1 ) KSTP = 0
          ELSE
            KSTP = 0
          END IF
          CALL MFUSG_RDSTRESS() ! second time in run, read restart
          IF ( GSFLOW_flag==ACTIVE ) THEN    !RGN added check for MF only mode 2/21/19
            IF ( ISSFLG(KKPER).EQ.1 ) CALL error_stop
     &           ('cannot run steady state after first stress period.',
     &            ERROR_modflow)
!            IF ( ISSFLG(1).EQ.0 ) Delt_save = DELT ! rsr, delt_save set in MFUSG_INIT
            IF ( DELT.NE.Delt_save )
     &           CALL error_stop('cannot change DELT', ERROR_time)
          END IF
        ENDIF
        iss = ISSFLG(KKPER)
        IF ( GSFLOW_flag==ACTIVE .AND. iss==0 ) gsflag = ACTIVE
      ELSE
        CALL MFUSG_RDSTRESS() ! second time in run, read restart
      ENDIF
C -------------------------------------------------------------------------------
        IF ( KSTP == 0 ) KKSTP = 1
C7C-----SIMULATE EACH TIME STEP.
        itimestep = 1
        IF ( Model==MODFLOW ) itimestep = NSTP(KPER)
        DO 90 iii = 1, itimestep
          KSTP = KSTP + 1
          KKSTP = KSTP
C
          IF(IUIHM.GT.0)
     *    WRITE(IUIHM,*)' Starting Time Step: ',KSTP
C
C7C1----COME BACK TO 10 HERE WITH REDUCED TIME STEP SIZE WHEN ADAPTED TO REDUCE
10        CONTINUE
C----------------------------------------------------------------------------------       
CFAST1-------IF FASTFORWARDING, SET HNEW TO LATEST VALUE AND FASTFORWARD AS NEEDED
          IF (IFAST.NE.0) THEN
C ----------READ INITIAL CONDITIONS IF TIME IS LESS THAN FILE                
            IF(IFASTH.NE.0) CALL GWF2FASTFORWARD(KKPER,KKSTP) 
            IF(IFASTC.NE.0) CALL GWT2FASTFORWARD(KKPER,KKSTP) 
            IF(IFAST.EQ.1) GO TO 90     ! JUMP TO NEXT TIME STEP
!            IF(IFAST.EQ.2) GO TO 100    ! JUMP TO NEXT STRESS PERIOD
            IF(IFAST.EQ.2) RETURN    ! JUMP TO NEXT STRESS PERIOD  ?????
            IF(IFAST.EQ.3) THEN         ! FOUND FASTFORWARD DATA
              IFAST = 0                 ! RESET IFAST
              KITER = MXITER / 2        ! FOR ADAPTIVE TIME STEPPING USE DELTAT 
              GO TO 234                 ! BEFORE ATS CHECKS IF STRESS PERIOD IS OVER
            ENDIF    
          ENDIF  
C----------------------------------------------------------------------------------
CBOOT-------IF BOOTSTRAPSCALING, COMPUTE THE SCALING FACTOR 
          IF(IUGBOOT.NE.0) CALL GWF2BOOTSTRAPSCALING(KKPER,KKSTP) 
C----------------------------------------------------------------------------------  
C-------CALCULATE TIME STEP LENGTH. SET HOLD=HNEW AND SO TO SN          
          IF(IUIHM.GT.0)
     *      WRITE(IUIHM,*)' Before BAS7AD-stress period: ',KPER
C7C1----CALCULATE TIME STEP LENGTH. SET HOLD=HNEW.
          CALL GWF2BAS7AD(KKPER,KKSTP,TIB_unit)

C-------STOP IF TIME STEP IS NEGATIVE WITH MESSAGE          
          IF(DELT. LT. 0.0) THEN 
            WRITE(IOUT,652) DELT
652         FORMAT(10X,'*** NEGATIVE TIME STEP DELT =',G15.6,'***',/10X,
     1      'initial timestep size for this SP (DELTAT) is larger than' 
     1      ' the next print time in array TIMOT of the OC package')
            GO TO 110 ! GO TO END TO DEALLOCATE MEMORY AND END GRACEFULLY
          ENDIF 
C          
          IF(DPF_active) CALL GWF2DPF1AD !SET HOLDIM TO HNEWIM AND SOIM TO SNIM
C---------------------------------------------------------------------------------
C-------IF BOOTSTRAPPING, SET HNEW TO BOOTSTRAPPED VALUE
          IF(IUGBOOT.NE.0) CALL GWF2BOOTSTRAP(KKPER,KKSTP)          
C--------------------------------------------------------------------------------
C-------SKIP FLOW SOLUTION FOR S-S FLOW AND TRANSIENT TRANSPORT OR ONLY TRANSPORT
C--------------------------------------------------------------------------------
          IDOFLOW = 1
          IF(ISSFLG(KPER).EQ.1.AND.KSTP.GT.1.AND.ITRNSP.EQ.1)IDOFLOW=0
          IF((KPER.GT.1.OR.KSTP.GT.1).AND.ITRNSP.EQ.3) IDOFLOW=0 ! SS FLOW SOLVED ONLY FOR 1ST SP.
C          
          IF(ITRNSP.EQ.2.OR.ITRNSP.EQ.4) IDOFLOW = -1  ! NO FLOW SOLUTION, BUT READ HEADS    
          IF((KPER.GT.1.OR.KSTP.GT.1).AND.ITRNSP.EQ.4) IDOFLOW=0       ! ...BUT OVERRIDE FOR ITRNSP=4
          IF(ISSFLG(KPER).EQ.1.AND.KSTP.GT.1.AND.ITRNSP.EQ.2)IDOFLOW=0 ! ...BUT ALSO OVERRIDE FOR ITRNSP=2 IF SS AND AND KPER/KSTP > 1        
          IF(ITRNSP.EQ.5) THEN 
            IDOFLOW = 0
            KITER = 1
            ICNVG = 1
          ENDIF  
C          
          IF(IDOFLOW.LE.0)THEN
C-----------DETERMINE WHICH TRANSPORT OUTPUT IS NEEDED 
            IF(IATS.EQ.0) THEN 
                CALL GWF2BAS7OC(KKSTP,KKPER,ICNVG,OC_unit)
            ELSE
                CALL ATS1AD(KITER,KKSTP,KKPER,ICNVG,OC_unit,ISTOP,
     1          ISTRFINKP) 
            ENDIF    
            IF(IDOFLOW.EQ.0)THEN
c -------------- SKIP FLOW SOLUTION ENTIRELY.                
              GO TO 222   
            ELSEIF(IDOFLOW.EQ.-1) THEN
C-------------- READ HEADS, COMPUTE SATURATIONS AND MASS BALANCE BUT SKIP FLOW SOLUTION 
              CALL GWF2READHEADS(KKPER,KKSTP)
            ENDIF    
          ENDIF

C7C1----CALCULATE TIME STEP LENGTH. SET HOLD=HNEW.

C--------------------------------------------------------------------------------
C7C1A---PREPARE ARRAYS FOR THIS TIME STEP FOR VARIOUS TRANSIENT PACKAGES
C--------DM: Prepare TVM package to set up K and S values, prior to other packages
          IF(TVM_active) CALL TVMU2AD(TVM_unit,CLN_unit,SFR_unit,
     1                                DPF_unit,HFB_unit,KKPER,GWT_unit)
C--------END DM
          IF(CHD_active) CALL GWF2CHD7AD(KKPER)
          IF(IUIHM.GT.0)
     *      WRITE(IUIHM,*)' Before GWF2BCFU1AD-stress period: ',KPER   
          IF( BCF_active.OR.LPF_active ) CALL GWF2BCFU1AD(KPER)

!          IF(RES_active) CALL GWF2RES7U1AD(KKSTP,KKPER)
          IF(FHB_active) CALL GWF2FHB7AD()

          IF(QRT_active) CALL GWF2QRT8U1AD
CSP (DO IN EVERY ITERATION AFTER H IS UPDATED WITHIN FM ITSELF)
          IF(DRT_active) CALL GWF2DRT8U1AD
          IF(LAKE_active) CALL GWF2LAK7AD(KKPER,KKSTP,GWT_unit)
          IF(UZF_active) CALL GWF2UZF1AD(KKPER, KKSTP)
          !IF(AG_active) CALL GWF2AG7AD(AG_unit,KKPER)
          IF( SFR_active ) CALL GWF2SFR7AD(LAKE_unit)
C
C---------INDICATE IN PRINTOUT THAT SOLUTION IS FOR HEADS
          IF ( Model==MODFLOW ) THEN
          WRITE(IOUT,38)
38        FORMAT(1X,85('-'))          
            CALL UMESPR('SOLVING FOR HEAD',' ',IOUT)
            WRITE(*,25)KPER,KSTP
   25       FORMAT(' Solving:  Stress period: ',i5,4x,
     &       'Time step: ',i5,4x,'Groundwater Flow Eqn.')
          ENDIF
C
C7C2----ITERATIVELY FORMULATE AND SOLVE THE FLOW EQUATIONS.
          Szcheck = OFF
          IF ( gsflag==ACTIVE ) Szcheck = ACTIVE
          DO 30 KITER = 1, MXITER
            KKITER = KITER
            ITREAL2 = KITER
            ITREAL = KITER

31          CONTINUE
C
C7C2A---FORMULATE THE FINITE DIFFERENCE EQUATIONS.
            IF(IUIHM.GT.0)
     *        WRITE(IUIHM,*)' Before GWF2BAS7U1FM-stress period: ',KPER 
            CALL GWF2BAS7U1FM
            IF(BCF_active) CALL GWF2BCFU1FM(KKITER,KKSTP,KKPER)
C-------------FORMULATE FOR CLN DOMAIN EQUATIONS AND THEIR INTERACTION WITH BCF DOMAIN            
            IF(CLN_active) CALL CLN1FM(KKPER)
C-------------FORMULATE IMMOBILE DOMAIN FLOW EQUATION AND TERMS
            IF(DPF_active) CALL GWF2DPFU1FM(KKPER)
C-----------IF DENSITY DRIVEN FLOW THEN UPDATE RHS WITH DENSITY TERMS
           IF(DDF_active) CALL DDF1FM(KKSTP,KKPER)            
C
C---------------------------------------------------------------------------------
C7C2B-------ADJUST AMAT FOR SECOND ORDER CORRECTION OF K, AND VARIABLE CONTRIBUTING FACTORS (IFLALPHAn=1) 
C7C2B-------ON UNCONFINED GHOST NODE TERM 
CSP            IF(INGNC.NE.0)THEN
CSP              CALL SGNC2BCFU1S        
CSP            ENDIF 
CSP            IF(INGNC2.NE.0)THEN
CSP              CALL SGNCT2BCFU1S        
CSP            ENDIF 
            IF(INGNCn.NE.0)THEN
              CALL SGNCn2BCFU1S        
            ENDIF     
C--------DM: Call TVM package to adjust formulation for storage changes
            IF(TVM_active) CALL TVMU2FM(KKITER,KKSTP,KKPER)
C----------------------------------------------------------------------------------            
C7C2C--------------FORMULATE BOUNDARIES            
            IF(HFB_active) CALL GWF2HFB7U1FM
            IF(IUIHM.GT.0)
     *        WRITE(IUIHM,*)' Before GWF2WEL7U1FM-stress period: ',KPER            
            IF(WELL_active) CALL GWF2WEL7U1FM()
            IF(SGB_active) CALL GLO2SGBU1FM()
            IF(DRN_active) CALL GWF2DRN7U1FM()
            IF(IUIHM.GT.0)
     *        WRITE(IUIHM,*)' Before GWF2RIV7U1FM-stress period: ',KPER            
            IF(RIV_active) CALL GWF2RIV7U1FM()
            IF(EVT_active) THEN
              IF(LAKE_active.AND.NEVTOP.EQ.3) CALL GWF2LAK7ST(0)
              IF(IUIHM.GT.0)
     *        WRITE(IUIHM,*)' Before GWF2EVT8U1FM-stress period: ',KPER              
              CALL GWF2EVT8U1FM
              IF(LAKE_active.AND.NEVTOP.EQ.3) CALL GWF2LAK7ST(1)
            END IF
            IF(IUIHM.GT.0)
     *        WRITE(IUIHM,*)' Before GWF2GHB7U1FM-stress period: ',KPER            
            IF(GHB_active) CALL GWF2GHB7U1FM()
            IF(FHB_active) CALL GWF2FHB7U1FM()
!            IF(RES_active) CALL GWF2RES7U1FM()
            IF(STR_active) CALL GWF2STR7U1FM()
            IF(ETS_active) THEN 
              IF(LAKE_active.AND.NETSOP.EQ.3) CALL GWF2LAK7ST(0)  
              CALL GWF2ETS8U1FM
              IF(LAKE_active.AND.NETSOP.EQ.3) CALL GWF2LAK7ST(1)
            ENDIF  
            IF(DRT_active) CALL GWF2DRT8U1FM()
            IF(QRT_active) CALL GWF2QRT8U1FM()
            IF(SUB_active) CALL GWF2SUB7U1FM(KKPER,KKITER,RTS_unit)
C----------------------------------------------------------------------------

!  Call the PRMS modules that need to be inside the iteration loop
            IF ( (Szcheck==ACTIVE .AND. Model==GSFLOW) ) THEN
              IF ( PRMS_land_iteration_flag==CANOPY ) THEN
                IF ( canopy_flag==ACTIVE ) retval = intcp()
                IF ( snow_flag==ACTIVE ) THEN
                  retval = snowcomp()
                  IF ( Glacier_flag==1 ) THEN
                    retval = glacr()
                  ENDIF
                ENDIF
              ENDIF
              IF ( PRMS_land_iteration_flag>0 ) retval = srunoff()
              IF ( AG_flag==ACTIVE ) THEN
                retval = soilzone_ag()
              ELSE
                retval = soilzone()
              ENDIF
              IF ( activeHRU_inactiveCELL_flag == ACTIVE )
     &             CALL gwflow_inactive_cell()
              retval = gsflow_prms2usg()
              Sziters = Sziters + 1
              Maxgziter = KKITER
              IF ( KKITER==Mxsziter ) Szcheck = OFF ! stop calling PRMS in iteration loop
            ELSEIF ( iss==0 ) THEN
              IF ( KKITER==Mxsziter+1 ) Stopcount = Stopcount + 1
            ENDIF
            IF(LAKE_active) CALL GWF2LAK7U1FM(KKITER,KKPER,KKSTP,
     1                                        SFR_unit,UZF_unit)
            IF(UZF_active) CALL GWF2UZF1FM(KKPER,KKSTP,KKITER)  
            IF(RCH_active) THEN
               IF(LAKE_active.AND.NRCHOP.EQ.3) CALL GWF2LAK7ST(0)
               IF(IUIHM.GT.0)
     *        WRITE(IUIHM,*)' Before GWF2RCH8U1FM-stress period: ',KPER               
               CALL GWF2RCH8U1FM(KKITER,KKSTP,KKPER)
               IF(LAKE_active.AND.NRCHOP.EQ.3) CALL GWF2LAK7ST(1)
            END IF
            !call evt
            IF(SFR_active) CALL GWF2SFR7U1FM(KKITER,KKPER,KKSTP,
     1                                      LAKE_unit,RCH_unit,NLAKESAR)
            IF ( Szcheck==ACTIVE .AND. GSFLOW_flag==1 )
     1       retval = GSFLOW_USG2PRMS()
!            IF(AG_active)
!     +         CALL GWF2AG7FM(Kkper, Kkstp, Kkiter,AG_unit,AGCONVERGE)
C
C----------------------------------------------------------------------------
C1TRANSPORT ----IF ITRNSP = 2 OR 4 THEN DO NOT SOLVE FOR FLOW            
            IF(IDOFLOW.EQ.-1)THEN
              IF(INGNCn.GT.0) CALL GNCn2DISU1FM  
C2TRANSPORT----TRANSFER FLOW TERMS INTO AMATFL FOR USE IN MASS BALANCE CALCULATION
              DO J=1,NJA
                AMATFL(J) = AMAT(J)
              ENDDO
              GO TO 111 ! SKIP FLOW SOLUTION AND JUMP TO MASS BALANCE CALCULATIONS
            ENDIF  
C----------------------------------------------------------------------------            
C7C2D---MAKE ONE CUT AT AN APPROXIMATE SOLUTION.
            IF (SMS_active) THEN
              IF(IUIHM.GT.0)
     *        WRITE(IUIHM,*)' Before GLO2SMS1AP-stress period: ',KPER 
              CALL GLO2SMS1AP(IOUT,KITER,ICNVG,KSTP,KPER)
              IF(IBFLAG.EQ.1) GO TO 31
              IF(IUIHM.GT.0) THEN
                WRITE(IUIHM,*)' After SMS1AP-stress period: ',KPER
                WRITE(IUIHM,*)'KITER, MXITER: ', KITER, MXITER
                WRITE(IUIHM,*)'ICNVG: ', ICNVG
                IF (IFRCNVG.EQ.1.AND.KITER.EQ.MXITER) THEN
                   IF(IUIHM. GT. 0)
     *               WRITE(IUIHM,*)'CONVERGED DUE TO FORCED CRETERION'
                END IF
              ENDIF              
            END IF 
C            !kkz - flush both IUIHM and IOUT after each time step
            IF(IUIHM. GT. 0) FLUSH(IUIHM)
            FLUSH(IOUT)
C----------------------------------------------------------------------------            
C7C2Di------IF SHARP INTERFACE MODEL THEN CALL SALTWATER MODEL HERE  
C-----------AND THEN UPDATE INTERFACE ELEVATION ARRAY
            IF(DDF_active)THEN
              CALL ZETACALC
            ENDIF            
C
C----------------------------------------------------------------------------
C7C2E---IF CONVERGENCE CRITERION HAS BEEN MET STOP ITERATING.
C
            IF (ICNVG.EQ.1) GOTO 33
  30      CONTINUE
          KITER = MXITER
C
   33     CONTINUE
!          kkiter = itreal
C----------------------------------------------------------------------------
C7C3----SET OUTPUT FLAGS AND TIME STEPPING.
          ISTOP = 0   !FLAG TO STOP (DELTAT IS LESS THAN TMINAT)
          ISTRFINKP = ISTRFIN
          ISTRFIN = 0 !FLAG TO INDICATE END OF STRESS PERIOD WITH ATS
          IF(IATS.EQ.0) THEN 
C7C3A----DETERMINE WHICH OUTPUT IS NEEDED AT EACH TIME STEP            
            IF(IUIHM.GT.0)
     *        WRITE(IUIHM,*)' Before BAS7OC-stress period: ',KPER   
            CALL GWF2BAS7OC(KKSTP,KKPER,ICNVG,OC_unit)
          ELSE
            IF(ICNVG.EQ.1)THEN  
C7C3B----SET PRINT FLAGS                   
              CALL ATS1AD(KITER,KKSTP,KKPER,ICNVG,OC_unit,ISTOP,
     1          ISTRFINKP)
            ELSE
C7C3C----CUT TIME STEP SIZE, RESET ARRAYS AND GO BACK TO REDO FOR FAILED STEP
              CALL ATS1CT(KITER,KKSTP,KKPER,ICNVG,OC_unit,ISTOP,
     1            EVT_unit,RCH_unit)
              IF(DPF_active) CALL ATS1DPFCT  !RESET HNEWIM AND SNIM FROM OLD VALUES
              IF(ISTOP.EQ.0) GO TO 10
            ENDIF
          ENDIF    
C ----------------------------------------------------------------------------
111       CONTINUE    ! SKIP TO HERE TO COMPUTE CBC TERMS AND FLOW BUDGETS (BUT NEED AMATFL)
C-----------------------------------------------------------------------------
C7C4-------RESET AMAT TO PRE-GHOST CONDITIONS FOR ALL GNC NODES FOR MASS BALANCE
          IF(INGNCn.NE.0)THEN
            CALL SGNCn2BCFU1BDADJ1
          ENDIF
C
C-----------------------------------------------------------------------------
C7C5-------RESET AMAT TO PRE-IMPLICIT DENSITY TERM FOR MASS BALANCE
          IF(DDF_active)THEN
            CALL SDDF1BDADJ
          ENDIF
C-----------------------------------------------------------------   
C
C7C4A----CALCULATE BUDGET TERMS. SAVE CELL-BY-CELL FLOW TERMS.
          MSUM = 1 
C2-----INITIALIZE FLOW ACCUMULATION ARRAY
      ALLOCATE(FLOWJA(NJA))    
      FLOWJA=0.0
C7C4A1----COMPUTE STORAGE TERMS          
          IF(IUIHM.GT.0)
     *      WRITE(IUIHM,*)' Before BCFU1BDS-stress period: ',KPER      
          IF (BCF_active)
     *        CALL GWF2BCFU1BDS(KKSTP,KKPER,TVM_unit,DDF_unit)
          IF (CLN_active) CALL CLN1BDS(KKSTP,KKPER)
          IF(DPF_active)THEN
            CALL GWF2DPFU1BDS(KKSTP,KKPER)
          ENDIF
C74A2-----COMPUTE FLOW FROM CONSTANT HEAD AND CBC FLOWS 
          IF (BCF_active) THEN
            IF(IUIHM.GT.0)
     *      WRITE(IUIHM,*)' Before BCFU1BDADJ-stress period: ',KPER   
            CALL GWF2BCFU1BDADJ(KKSTP,KKPER)
          ENDIF
          IF (CLN_active) THEN
            CALL CLN1BDADJ(KKSTP,KKPER)
          ENDIF
C---------------------------------------------------------------------
C7C4B-----ADJUST THE GNC CORRECTIONS 
          IF(INGNCn.NE.0)THEN
c  
            CALL SGNCn2BCFU1BDADJ 
          ENDIF          
C---------------------------------------------------------------------
C7C4C------IF DENSITY DRIVEN FLOW THEN CORRECT FOR DENSITY TERMS
          IF(DDF_unit. GT.0) CALL DDF1ADJ(KKSTP,KKPER) 
C--------------------------------------------------------------------------------
C7C5B-------FILL FLOW MASS BALANCE ERROR ARRAY           
          CALL GWF2BCFU1FMBE(KSTP,KPER)            
C---------------------------------------------------------------------
C7C5----SAVE CELL-BY-CELL FLOW TERMS 
          IF (BCF_active) THEN
            IF(IUIHM.GT.0)
     *      WRITE(IUIHM,*)' Before BCFU1BDCHWR-stress period: ',KPER  
            CALL GWF2BCFU1BDCHWR(KKSTP,KKPER)  
            CALL GWF2BCFU1BDADJWR(KKSTP,KKPER)
            IF(CLN_active) CALL GWF2BCFU1BDCLNWR(KKSTP,KKPER)
          ENDIF
          IF (CLN_active) THEN
            CALL GWF2CLNU1BDCHWR(KKSTP,KKPER)  
            CALL CLN1BDWR(KKSTP,KKPER)
            IF(BCF_active) CALL CLN1BDGWFWR(KKSTP,KKPER)
          ENDIF   
C---------------------------------------------------------------------
C7C5C-------DEALLOCATE FLOWJA AS ITS USE IS OVER          
          DEALLOCATE(FLOWJA)
C--------------------------------------------------------------------------------               
C7C6----CALCULATE AND SAVE BUDGET TERMS FOR BOUNDARIES  
          IF(IUIHM.GT.0)
     *      WRITE(IUIHM,*)' Before WEL7U1BD-stress period: ',KPER
          IF(WELL_active) CALL GWF2WEL7U1BD(KKSTP,KKPER)
          IF(SGB_active) CALL GLO2SGBU1BD(KKSTP,KKPER)
          IF(IUIHM.GT.0)
     *      WRITE(IUIHM,*)' Before GWF2DRN7U1BD-stress period: ',KPER 
          IF(DRN_active) CALL GWF2DRN7U1BD(KKSTP,KKPER)
          IF(IUIHM.GT.0)
     *      WRITE(IUIHM,*)' Before GWF2RIV7U1BD-stress period: ',KPER 
          IF(RIV_active) CALL GWF2RIV7U1BD(KKSTP,KKPER)
C
          IF(EVT_active) THEN
             IF(LAKE_active.AND.NEVTOP.EQ.3) CALL GWF2LAK7ST(0)
          IF(IUIHM.GT.0)
     *      WRITE(IUIHM,*)' Before GWF2EVT8U1BD-stress period: ',KPER  
             CALL GWF2EVT8U1BD(KKSTP,KKPER,GWT_unit)
             IF(LAKE_active.AND.NEVTOP.EQ.3) CALL GWF2LAK7ST(1)
          END IF
C
          IF(IUIHM.GT.0)
     *      WRITE(IUIHM,*)' Before GWF2GHB7U1BD-stress period: ',KPER 
          IF(GHB_active) CALL GWF2GHB7U1BD(KKSTP,KKPER)
C
          IF(RCH_active) THEN
             IF(LAKE_active.AND.NRCHOP.EQ.3) CALL GWF2LAK7ST(0)
          IF(IUIHM.GT.0)
     *      WRITE(IUIHM,*)' Before GWF2RCH8U1BD-stress period: ',KPER  
             CALL GWF2RCH8U1BD(KKSTP,KKPER,GWT_unit)
             IF(LAKE_active.AND.NRCHOP.EQ.3) CALL GWF2LAK7ST(1)
          END IF
C
          IF(FHB_active) CALL GWF2FHB7U1BD(KKSTP,KKPER)
!          IF(RES_active) CALL GWF2RES7U1BD(KKSTP,KKPER)
          IF(STR_active) CALL GWF2STR7U1BD(KKSTP,KKPER)
          IF(ETS_active) THEN 
            IF(LAKE_active.AND.NETSOP.EQ.3) CALL GWF2LAK7ST(0)
            CALL GWF2ETS8U1BD(KKSTP,KKPER,GWT_unit)
            IF(LAKE_active.AND.NETSOP.EQ.3) CALL GWF2LAK7ST(1)
          END IF
          IF(DRT_active) CALL GWF2DRT8U1BD(KKSTP,KKPER)
          IF(QRT_active) CALL GWF2QRT8U1BD(KKSTP,KKPER)
          IF(SFR_active) CALL GWF2SFR7U1BD(KKSTP,KKPER,GWT_unit,
     1                        LAKE_unit,GAGE_unit,UZF_unit,NSOL,
     2                        RCH_unit)
          IF(LAKE_active) CALL GWF2LAK7U1BD(KKPER,KKSTP,GAGE_unit,
     1                            SFR_unit,UZF_unit,GWT_unit,NSOL,0)
          IF(UZF_active) CALL GWF2UZF1BD(KKSTP,KKPER)
          !!!!call rch, evt
!          IF(MNW2_active) CALL GWF2MNW27BD(KKSTP,KKPER)
          IF(SUB_active) CALL GWF2SUB7U1BD(KKSTP,KKPER)
C
C-----------ADJUST ADAPTIVE TIME STEP SIZE, RELATED ITEMS (RTS/ETS), AND UPDATES (RECH/EVTR)
CCC             IF(IATS.NE.0) CALL ATS1AJ(KITER,KKSTP,KKPER,ICNVG,
CCC     1          OC_unit,ISTRFIN,ISTOP,EVT_unit,RCH_unit,FHB_unit,QRT_unit)
C------------------------------------------------------------------------------------          
C ---------FOR ITRNSP = 2 OR 4, GO TO 222. NO FLOW SOLUTION TO CHECK FOR CONVERGENCE          
          IF(IDOFLOW .EQ.-1) THEN 
            ICNVG = 1
            GO TO 222
          ENDIF  
C------------------------------------------------------------------------------------ 
C  Observation simulated equivalents
CSP          CALL OBS2BAS7SE(HOB_unit)
CSP          IF(DROB_active) CALL OBS2DRN7SE()
CSP          IF(RVOB_active) CALL OBS2RIV7SE()
CSP          IF(GBOB_active) CALL OBS2GHB7SE()
CSP          IF(STOB_active) CALL OBS2STR7SE()
CSP          IF(CHOB_active) CALL OBS2CHD7SE(KKPER)
C
C7C6A---PRINT AND/OR SAVE DATA.
          IF(IUIHM.GT.0)
     *      WRITE(IUIHM,*)' Before GWF2BAS7OT-stress period: ',KPER   
          CALL GWF2BAS7OT(KKSTP,KKPER,ICNVG,1,ISTRFIN)
C--------PRINT INTERFACE ELEVATION FOR SWI RUN
          IF(DDF_unit. GT.0) CALL SWI1OT (KKSTP,KKPER,ICNVG,1)
C7C6B---PRINT AND/OR SAVE DUAL POROSITY FLOW DATA
          IF(DPF_active) CALL GWF2DPF1OT(KKSTP,KPER,ICNVG,1)
C          
!          IF(MNWI_active) CALL GWF2MNW2I7OT(NSTP(KKPER),KKSTP,KKPER)
          IF(SUB_active) CALL GWF2SUB7OT(KKSTP,KKPER,SUB_unit)
C
C------------------------------------------------------------------------------------
C7C6B---JUMP TO END OF PROGRAM IF CONVERGENCE WAS NOT ACHIEVED.
          IF(ICNVG.EQ.0) THEN
            NCVGERR=NCVGERR+1
            WRITE(IOUT,87) BUDPERC
   87       FORMAT(' FAILURE TO MEET SOLVER CONVERGENCE CRITERIA',/
     1             ' BUDGET PERCENT DISCREPANCY IS',F10.4)
            IF ( gsflag==OFF ) THEN
                IF(ABS(BUDPERC).GT.STOPER) THEN
                  WRITE(IOUT,*) 'STOPPING SIMULATION'
                  CALL MFUSG_CLEAN()
                  CALL USTOP(' ')
                END IF
            END IF
            WRITE(IOUT,*) 'CONTINUING EXECUTION'
            Convfail_cnt = Convfail_cnt + 1
            IF ( Print_debug>DEBUG_less )
     &           PRINT 9004, Nowyear, Nowmonth, Nowday, Convfail_cnt
          ENDIF
C
C7C6C---JUMP TO END OF PROGRAM IF ATS NEEDS TO STOP.
          IF(ISTOP.EQ.1) GO TO 110          
222       CONTINUE
C----------------------------------------------------------------------------------
C ---------SOLVE TRANSPORT IF TRANSPORT IS ACTIVE    
          IF(ITRNSP.EQ.1.OR.ITRNSP.EQ.2.OR.ITRNSP.EQ.3.OR.ITRNSP.EQ.4.
     *     OR.ITRNSP.EQ.5)
     *      CALL GWT2BCT1SOLVE(KITER,KSTP,KPER)
          
C-----------IF DENSITY DRIVEN FLOW THEN UPDATE DENSITY AFTER EVERY TRANSPORT SOLVE
           IF(DDF_active) CALL DDF1AD (DDF_unit)
C----------------------------------------------------------------------------------
          IF(LAKE_active.AND.GWT_active)
     1      CALL GWF2LAK7U1BD(KKPER,KKSTP,GAGE_unit,
     1                            SFR_unit,UZF_unit,GWT_unit,NSOL,1) 
234        CONTINUE           
C-----------ADJUST ADAPTIVE TIME STEP SIZE, RELATED ITEMS (RTS/ETS), AND UPDATES (RECH/EVTR)
              IF(IATS.NE.0) CALL ATS1AJ(KITER,KKSTP,KKPER,ICNVG,
     1          OC_unit,ISTRFIN,ISTOP,EVT_unit,RCH_unit,FHB_unit,
     2          QRT_unit)
C              
C------WITH ATS, JUMP OUT OF TIME-STEPPING LOOP IF STRESS PERIOD IS COMPLETE
       IF(ISTRFIN.EQ.1) GO TO 92
       IF(ISTRFINKP.EQ.3) GO TO 92
C 
C-----END OF TIME STEP (KSTP) AND STRESS PERIOD (KPER) LOOPS
   90   CONTINUE
92      CONTINUE      
C --------flush all output files here at end of time step loop that requested flushing (note that IUIHM and IOUT included in IFLUSHS)
        DO 95 I=1,CFLUSH
          FLUSH(IFLUSHS(I))
   95   CONTINUE
C        
!gsf100 CONTINUE
C

      IF ( gsflag==ACTIVE ) THEN
        II = MIN(ITDIM, Maxgziter)
        Iter_cnt(II) = Iter_cnt(II) + 1
        IF ( Maxgziter.GT.Max_sziters ) Max_sziters = Maxgziter
        II = MIN(ITDIM, ITREAL2)
        Mfiter_cnt(II) = Mfiter_cnt(II) + 1
        Iterations = Iterations + ITREAL2
        IF ( KKITER.GT.Max_iters ) Max_iters = ITREAL2
        IF ( Print_debug>DEBUG_less ) THEN
          IF ( Nowday.EQ.1 ) THEN
            PRINT 9002, Nowyear, Nowmonth, Nowday, KKPER, KKSTP,
     &                  Timestep, KKITER, Maxgziter
          ELSEIF ( KKITER.GT.75 ) THEN
            PRINT 9002, Nowyear, Nowmonth, Nowday, KKPER, KKSTP,
     &                  Timestep, KKITER, Maxgziter
          ENDIF
        ENDIF
        RETURN
      ENDIF
C
C     The steady-state stress period is solved before the PRMS loop.
C     Return so that solution is kept and the transient run can start.
      IF ( Steady_state==1 ) RETURN
C
C     A MODFLOW name file can contain more than one stress period. The
C     caller loops over NPER and finishes with MFUSG_CLEAN. Reset the
C     step counter so the next period starts at step 1.
      IF ( Model==MODFLOW ) THEN
        KSTP = 0
        RETURN
      ENDIF
C
110   CONTINUE
      CALL MFUSG_CLEAN()

 9002 FORMAT('Date: ', I0, 2('/',I2.2), '; Stress: ', I0, '; Step: ',I0,
     &       '; Simulation step: ', I0, /, 18X, 'MF iterations: ', I0,
     &       '; SZ iterations: ', I0, /)
 9004 FORMAT('***TIME STEP FAILED TO CONVERGE - Date:', I5, 2('/',I2.2),
     &       ' number: ', I0, /)

      END SUBROUTINE MFUSG_RUN
!
!***********************************************************************
!     MFUSG_CLEAN - After GSFLOW is done
!***********************************************************************
C
C     ************************************************************************
C     Close out MODFLOW
C     ************************************************************************
      SUBROUTINE MFUSG_CLEAN()
C
C
!     ------------------------------------------------------------------
!        SPECIFICATIONS:
!     ------------------------------------------------------------------
      USE GSFMODFLOW
      USE PRMS_CONSTANTS, ONLY: SAVE_INIT, ACTIVE, DEBUG_less, MODFLOW
      USE PRMS_MODULE, ONLY: Timestep, Save_vars_to_file, GSFLOW_flag,
     &    Print_debug, Gsf_unt
      USE GLOBAL, ONLY: IOUT,INGNCn
!      USE GWFBASMODULE, ONLY: DELT
      use GSFIUNIT
      IMPLICIT NONE
!***********************************************************************
C
C8------END OF SIMULATION
C-------SAVE RESTART RECORDS FOR SUB PACKAGE
C 110   CONTINUE
      IF(SUB_active) CALL GWF2SUB7SV()
C-------WRITE RESTART INFORMATION FOR HEADS, SFR
      IF ( Save_vars_to_file==ACTIVE ) THEN
!        CALL RESTART1WRITE()
        IF ( GSFLOW_flag==ACTIVE )CALL gsflow_modflow_restart(SAVE_INIT)
      ENDIF
C
C  Observation output
CSP      IF(HOB_active) CALL OBS2BAS7OT(HOB_unit)
CSP      IF(DROB_active) CALL OBS2DRN7OT()
CSP      IF(RVOB_active) CALL OBS2RIV7OT()
CSP      IF(GBOB_active) CALL OBS2GHB7OT()
CSP      IF(STOB_active) CALL OBS2STR7OT()
CSP      IF(CHOB_active) CALL OBS2CHD7OT()
      CALL GLO1BAS6ET(IOUT,IBDT,1)
C
C9------CLOSE FILES AND DEALLOCATE MEMORY.  GWF2BAS7U1DA MUST BE CALLED
C9------LAST BECAUSE IT DEALLOCATES IUNIT.
      IF(BCF_active) CALL GWF2BCFU1DA(LPF_unit)
C-----DEALLOCTE MODULES OF DENSITY DEPENDENT FLOW TERMS      
      IF(DDF_active) CALL DDF1DA()
CSP      IF(LPF_unit.GT.0.AND.IDEALLOC_LPF.EQ.0) CALL GWF2LPFU1DA
C-----DEALLOCATE BOUNDARY MODULES      
      IF(WELL_active) CALL GWF2WEL7U1DA()
      IF(SGB_active) CALL GLO2SGBU1DA()
      IF(DRN_active) CALL GWF2DRN7U1DA()
      IF(RIV_active) CALL GWF2RIV7U1DA()
      IF(EVT_active) CALL GWF2EVT8U1DA(BCT_unit)
      IF(GHB_active) CALL GWF2GHB7U1DA()
      IF(RCH_active) CALL GWF2RCH8U1DA(BCT_unit)
      IF(FHB_active) CALL GWF2FHB7U1DA()
!      IF(RES_active) CALL GWF2RES7U1AD(KKSTP,KKPER)
      IF(STR_active) CALL GWF2STR7U1DA
      IF(CHD_active) CALL GWF2CHD7U1DA()
      IF(HFB_active) CALL GWF2HFB7U1DA()
      IF(LAKE_active .OR. SFR_active)CALL GWF2LAK7U1DA(LAKE_unit)

      IF(ETS_active) CALL GWF2ETS8U1DA(BCT_unit)
      IF(DRT_active) CALL GWF2DRT8U1DA()
      IF(QRT_active) CALL GWF2QRT8U1DA()
      IF(SFR_active) CALL GWF2SFR7U1DA()
      IF(GAGE_active) CALL GWF2GAG7U1DA()
!      IF(MNW2_active) CALL GWF2MNW27DA()
!      IF(MNWI_active) CALL GWF2MNW2I7DA()
      IF(SUB_active) CALL GWF2SUB7U1DA()
      IF(UZF_active) CALL GWF2UZF1DA()
      IF(SMS_active) CALL GWF2SMS7U1DA()
!      CALL OBS2BAS7DA(HOB_unit)
!      IF(DROB_active) CALL OBS2DRN7DA()
!      IF(RVOB_active) CALL OBS2RIV7DA()
!      IF(GBOB_active) CALL OBS2GHB7DA()
!      IF(STOB_active) CALL OBS2STR7DA()
!      IF(CHOB_active) CALL OBS2CHD7DA()
!      IF(AG_active) CALL GWF2AG7DA()
       IF(INGNCn.GT.0) CALL GNCn2DISU1DA 
C --------DEALLOCATE TRANSPORT RELATED ARRAYS      
      IF(BCT_active) CALL GWT2BCT1DA
      IF(DPT_active) CALL GWT2DPT1DA        
C--------DM: Deallocate TVM package arrays
      IF(TVM_active) CALL TVMU2DA
C--------END DM
      CALL GWF2BAS7U1DA()
      CALL XMD7DA
      CALL XMDLIBDA           
C
      IF ( GSFLOW_flag==ACTIVE .and. Timestep > 0 ) THEN
        PRINT 9001, Timestep, Convfail_cnt, Iterations, Sziters,
     &            FLOAT(Iterations)/FLOAT(Timestep),
     &            FLOAT(Sziters)/FLOAT(Timestep), Max_iters, Max_sziters
        IF ( Stopcount>0 ) PRINT 9005, Stopcount
        IF ( Print_debug>DEBUG_less ) THEN
          PRINT 9003, 'MF iteration distribution:', Mfiter_cnt
          PRINT 9007, 'SZ computation distribution:', Iter_cnt
        ENDIF
        WRITE(Gsf_unt,9001) Timestep, Convfail_cnt, Iterations, Sziters,
     &            FLOAT(Iterations)/FLOAT(Timestep),
     &            FLOAT(Sziters)/FLOAT(Timestep), Max_iters, Max_sziters
        IF ( Stopcount>0 ) WRITE(Gsf_unt,9005) Stopcount
        IF ( Print_debug>DEBUG_less ) THEN
          WRITE(Gsf_unt,9003) 'MF iteration distribution:', Mfiter_cnt
          WRITE(Gsf_unt,9007) 'SZ computation distribution:', Iter_cnt
        ENDIF
      ENDIF

C10-----END OF PROGRAM.
!      IF(NCVGERR.GT.0) THEN
      IF(NCVGERR.GT.0 .or. ICNVG.EQ.0) THEN
        WRITE(*,*) 'FAILED TO MEET SOLVER CONVERGENCE CRITERIA ',
     1          NCVGERR,' TIME(S)'
      ELSE
        PRINT '(A,/)', ' Normal termination of simulation'
      END IF

      CALL USTOP(' ')

 9001 FORMAT (' Number of time steps: ', I9,
     &        ';  Number of non-convergence: ', I4, /, ' MF iterations:'
     &        , I17, ';  SZ iterations: ', I16, /,
     &        ' Average MF iterations: ', F8.2,
     &        ';  Average SZ iterations: ', F8.2, /,
     &        ' Maximum MF iterations: ', I8,
     &        ';  Maximum SZ iterations: ', I8, /)
 9003 FORMAT (A, 2X, 10I5, /, 10(28X, 10I5, /), /)
 9005 FORMAT ('mxsziter reached: ', I0, /)
 9007 FORMAT (A, 10I5, /, 10(28X, 10I5, /))

C
      END SUBROUTINE MFUSG_CLEAN
!
      SUBROUTINE GETNAMFIL(FNAME)
C     ******************************************************************
C     GET THE NAME OF THE NAME FILE
C     ******************************************************************
      use PRMS_CONTROL_FILE, only: control_string
      use prms_utils, only: numchars, read_error
      use GSFMODFLOW, only: Modflow_name, Name_cmdline
C        SPECIFICATIONS:
C
C     ------------------------------------------------------------------
      EXTERNAL :: USTOP
      CHARACTER*(*) FNAME
!      CHARACTER*400 COMLIN
      LOGICAL EXISTS
      INTEGER nc
C     ------------------------------------------------------------------
C
C Get name file from command line or user interaction.
        FNAME=' '
!        COMLIN=' '
        IF ( Name_cmdline == 0 ) THEN
          IF ( control_string(Modflow_name, 'modflow_name')/=0 )
     &         CALL read_error(5, 'modflow_name')
        ENDIF
        FNAME = Modflow_name
C *** Subroutines GETARG and GETCL are extensions to Fortran 90/95 that
C *** allow a program to retrieve command-line arguments.  To enable
C *** Modflow-2000 to read the name of a Name file from the command
C *** line, either GETARG or GETCL must be called, but not both.  As
C *** distributed, the call to GETARG is uncommented.  For compilers
C *** that support GETCL but not GETARG, comment out the call to GETARG
C *** and uncomment the call to GETCL.  The calls to both GETARG and
C *** GETCL may be commented out for compilers that do not support
C *** either extension.
!        CALL GETARG(1,COMLIN)
C        CALL GETCL(COMLIN)
!        IF(COMLIN.NE.' ') FNAME=COMLIN
!      ENDIF
!      IF ( FNAME(:1).EQ.' ' ) THEN
!  15    WRITE (*,*) ' Enter the path of the NAME FILE or "quit": '
!        READ (*,'(A)') FNAME
!        IF ( FNAME(:4)=='quit' .OR. FNAME(:4)=='QUIT' )
!     &       CALL USTOP(' ')
!        IF (FNAME(:1).EQ.' ') GOTO 15
!      ENDIF
   15  nc = numchars(FNAME)
        INQUIRE (FILE=FNAME(:nc),EXIST=EXISTS)
        IF(.NOT.EXISTS) THEN
          PRINT '(/,A,A,/)', 'Name File does not exist: ', FNAME(:nc)
          PRINT *, ' Enter a different Name File path or "quit": '
          READ (*,'(A)') FNAME
          IF ( FNAME(:4)=='quit' .OR. FNAME(:4)=='QUIT'
     &         .OR. FNAME(:1)==' ' ) CALL USTOP(' ')
          GOTO 15
        ENDIF
C
      RETURN
      END SUBROUTINE GETNAMFIL
C
      SUBROUTINE GLO1BAS6ET(IOUT,IBDT,IPRTIM)
C     ******************************************************************
C     Get end time and calculate elapsed time
C     ******************************************************************
C
C        SPECIFICATIONS:
C     ------------------------------------------------------------------
      implicit none
      INTRINSIC :: INT, NINT, MOD
      REAL :: RSECS, ELSEC
      INTEGER :: I, IPRTIM, IOUT, NDAYS, LEAP, IBD, IED
      INTEGER :: M, MB, MC, ME, NM, NHOURS, NMINS, NSECS, MSECS, NRSECS
      INTEGER IBDT(8), IEDT(8), IDPM(12)
      DATA IDPM/31,28,31,30,31,30,31,31,30,31,30,31/ ! Days per month
      INTEGER, PARAMETER :: NSPD = 86400  ! Seconds per day
      REAL, PARAMETER :: SEC_PER_DAY = 86400.0  ! Seconds per day
C     ------------------------------------------------------------------
C
C     Get current date and time, assign to IEDT, and write.
      CALL DATE_AND_TIME(VALUES=IEDT)
      WRITE(*,1000) (IEDT(I),I=1,3),(IEDT(I),I=5,7)
 1000 FORMAT(//,' Run end date and time (yyyy/mm/dd hh:mm:ss): ',
     &       I4,2('/',I2.2),I3,2(':',I2.2))
      IF(IPRTIM.GT.0) THEN
        WRITE(IOUT,'(1X)')
        WRITE(IOUT,1000) (IEDT(I),I=1,3),(IEDT(I),I=5,7)
      END IF
C
C     Calculate elapsed time in days and seconds
      NDAYS=0
      LEAP=0
      IF (MOD(IEDT(1),4).EQ.0) LEAP = 1
      IBD = IBDT(3)            ! BEGIN DAY
      IED = IEDT(3)            ! END DAY
C     FIND DAYS
      IF (IBDT(2).NE.IEDT(2)) THEN
C       MONTHS DIFFER
        MB = IBDT(2)             ! BEGIN MONTH
        ME = IEDT(2)             ! END MONTH
        NM = ME-MB+1             ! NUMBER OF MONTHS TO LOOK AT
        IF (MB.GT.ME) NM = NM+12
        MC=MB-1
        DO 10 M=1,NM
          MC=MC+1                ! MC IS CURRENT MONTH
          IF (MC.EQ.13) MC = 1
          IF (MC.EQ.MB) THEN
            NDAYS = NDAYS+IDPM(MC)-IBD
            IF (MC.EQ.2) NDAYS = NDAYS + LEAP
          ELSEIF (MC.EQ.ME) THEN
            NDAYS = NDAYS+IED
          ELSE
            NDAYS = NDAYS+IDPM(MC)
            IF (MC.EQ.2) NDAYS = NDAYS + LEAP
          ENDIF
   10   CONTINUE
      ELSEIF (IBD.LT.IED) THEN
C       START AND END IN SAME MONTH, ONLY ACCOUNT FOR DAYS
        NDAYS = IED-IBD
      ENDIF
      ELSEC=FLOAT( NDAYS*NSPD )
C
C     ADD OR SUBTRACT SECONDS
      ELSEC = ELSEC+(IEDT(5)-IBDT(5))*3600.0
      ELSEC = ELSEC+(IEDT(6)-IBDT(6))*60.0
      ELSEC = ELSEC+(IEDT(7)-IBDT(7))
      ELSEC = ELSEC+(IEDT(8)-IBDT(8))*0.001
C
C     CONVERT SECONDS TO DAYS, HOURS, MINUTES, AND SECONDS
      NDAYS = INT(ELSEC/FLOAT(NSPD))
      RSECS = MOD(ELSEC,SEC_PER_DAY)
      NHOURS = INT(RSECS/3600.0)
      RSECS = MOD(RSECS,3600.0)
      NMINS = INT(RSECS/60.0)
      RSECS = MOD(RSECS,60.0)
      NSECS = INT(RSECS)
      RSECS = MOD(RSECS,1.0)
      MSECS = NINT(RSECS*1000.0)
      NRSECS = NSECS
      IF (RSECS.GE.0.5) NRSECS=NRSECS+1
C
C     Write elapsed time to screen
        IF (NDAYS.GT.0) THEN
          WRITE(*,1010) NDAYS,NHOURS,NMINS,NRSECS
 1010     FORMAT(' Elapsed run time: ',I0,' Days, ',I0,' Hours, ',I0,
     &           ' Minutes, ',I0,' Seconds',/)
        ELSEIF (NHOURS.GT.0) THEN
          WRITE(*,1020) NHOURS,NMINS,NRSECS
 1020     FORMAT(' Elapsed run time: ',I0,' Hours, ',I0,
     &           ' Minutes, ',I0,' Seconds',/)
        ELSEIF (NMINS.GT.0) THEN
          WRITE(*,1030) NMINS,NSECS,MSECS
 1030     FORMAT(' Elapsed run time: ',I0,' Minutes, ',
     &      I0,'.',I3.3,' Seconds',/)
        ELSE
          WRITE(*,1040) NSECS,MSECS
 1040     FORMAT(' Elapsed run time: ',I0,'.',I3.3,' Seconds',/)
        ENDIF
C
C     Write times to file if requested
      IF(IPRTIM.GT.0) THEN
        IF (NDAYS.GT.0) THEN
          WRITE(IOUT,1010) NDAYS,NHOURS,NMINS,NRSECS
        ELSEIF (NHOURS.GT.0) THEN
          WRITE(IOUT,1020) NHOURS,NMINS,NRSECS
        ELSEIF (NMINS.GT.0) THEN
          WRITE(IOUT,1030) NMINS,NSECS,MSECS
        ELSE
          WRITE(IOUT,1040) NSECS,MSECS
        ENDIF
      ENDIF
C
      RETURN
      END SUBROUTINE GLO1BAS6ET

!***********************************************************************
!     READ AND PREPARE INFORMATION FOR STRESS PERIOD.
C     READ CURRENT STRESS PERIOD'S BOUNDARY PACKAGE INFORMATION
!***********************************************************************
C
      SUBROUTINE MFUSG_RDSTRESS()
C
      USE PRMS_CONSTANTS, ONLY: NEARZERO, ACTIVE, ERROR_time
      USE PRMS_MODULE, ONLY: GSFLOW_flag
      USE GSFMODFLOW, ONLY: KKPER, KPER, NSOL, IOUTS, KKSTP,
     &                      Mft_to_sec, KSTP, ICNVG, ISTRFIN, ISTRFINKP
      USE GLOBAL, ONLY: ISSFLG, IOUT, ITRNSP,
     &                  IUIHM, NPER, IHMSIM
      USE PRMS_SET_TIME, ONLY: Timestep_seconds
      USE GWFBASMODULE, only: IBUDFL, ICBCFL, IHDDFL, ISPCFL, IATS, DELT
      use GSFIUNIT
      IMPLICIT NONE
      INTRINSIC :: ABS
!***********************************************************************
C -------------------------------------------------------------------------------
        integer :: IBUDFLAT, ICBCFLAT, IHDDFLAT, ISPCFLAT
C -------------------------------------------------------------------------------
        KKPER = KPER
C7B1------READ TRANSIENT IBOUND INFORMATION
        IF(TIB_active) CALL GWF2TIB1RP(TIB_unit,BCT_unit)
C7B2------READ ADAPTIVE TIME STEPPING PARAMETERS AND PRINT FLAGS
        IF(IATS.GT.0) THEN
          CALL GWF2BAS7OC(1,KKPER,ICNVG,OC_unit)
          IBUDFLAT = IBUDFL
          ICBCFLAT = ICBCFL
          IHDDFLAT = IHDDFL
          IF(ITRNSP.NE.0)THEN
            ISPCFLAT = ISPCFL
          ENDIF
        ENDIF
C7B0------Apply per-stress-period SMS solver settings (opt-in via
C7B0------STRESSPERIODSETTINGS) at stress-period start. Placed AFTER the OC
C7B0------per-SP apply above so SMS overrides OC when both are set, and
C7B0------BEFORE the outer DO KITER=1,MXITER loop so MXITER/tolerances take
C7B0------effect this SP. Inert unless the option is on.
        CALL SMS_PERSP_APPLY(KKPER)
C7B3------SET UP TIME VARIABLES
        ISTRFIN = 0 !FLAG TO INDICATE END OF STRESS PERIOD WITH ATS          
        ISTRFINKP = 0
C7A ihm------WRITE TO IHM DEBUG FILE IF OPENED
        IF(IUIHM. GT.0) THEN
          WRITE(IUIHM,*)' Starting the process for stress period: ',KPER
          WRITE(IUIHM,*)' Total Number of stress periods: ',NPER
        ENDIF
C -------------------------------------------------------------------------------
C7------SIMULATE EACH STRESS PERIOD.
        IF ( KSTP == 0 ) KKSTP = 1
        KKPER = KPER
        CALL GWF2BAS8ST(KKPER)
C ihm************ Integrated Model Addition - START ***************************** C
        IF(IHMSIM. GT.0) THEN
          call UpdateState(kper,IOUT,IUIHM)
          IF(IUIHM.GT.0)
     *      WRITE(IUIHM,*)' Finished Update State-stress period: ',KPER
        ENDIF
C ihm************ Integrated Model Addition -  END   ***************************** C
        IF(IUIHM.GT.0)
     *    WRITE(IUIHM,*)' Before GWF2SUB7ST-stress period: ',KPER       
        IF(SUB_active) CALL GWF2SUB7ST(KKPER)
        IF ( GSFLOW_flag==ACTIVE ) THEN
          IF ( ABS(Timestep_seconds-DELT*Mft_to_sec)>NEARZERO ) THEN
            WRITE (IOUT, 9003) Timestep_seconds, DELT, Mft_to_sec
            PRINT 9003, Timestep_seconds, DELT, Mft_to_sec
            ERROR STOP ERROR_time
          ENDIF
        ENDIF
C
C7B4-----READ AND PREPARE INFORMATION FOR STRESS PERIOD.
C-----------------------------------------------------------------------------------
C--------FOR TRANSIENT HFB CHANGE INPUTS HERE 
        IF(HFB_active) CALL GWF2HFB7U1RP(HFB_unit,KPER)
C--------DM: Call TVM package to set K and S values from end of prior stress period, and read new values 
        IF(TVM_active) CALL TVMU2RP(TVM_unit,CLN_unit,SFR_unit,
     1    DPF_unit,HFB_unit,KKPER,BCT_unit)  
        IF(CLN_active) CALL CLN1RP(CLN_unit)
c        
        IF(IUIHM.GT.0)
     *    WRITE(IUIHM,*)' Before GWF2WEL7U1RP-stress period: ',KPER   
        IF(WELL_active) CALL GWF2WEL7U1RP(WELL_unit,KPER)
        IF(SGB_active) CALL GLO2SGBU1RP(SGB_unit)
        IF(IUIHM.GT.0)
     *    WRITE(IUIHM,*)' Before GWF2DRN7U1RP-stress period: ',KPER
        IF(DRN_active) CALL GWF2DRN7U1RP(DRN_unit)
        IF(IUIHM.GT.0)
     *    WRITE(IUIHM,*)' Before GWF2RIV7U1RP-stress period: ',KPER
        IF(RIV_active) CALL GWF2RIV7U1RP(RIV_unit)
        IF(IUIHM.GT.0)
     *    WRITE(IUIHM,*)' Before GWF2EVT8U1RP-stress period: ',KPER
        IF(EVT_active) CALL GWF2EVT8U1RP(EVT_unit,EVS_unit,KPER)
        IF(IUIHM.GT.0)
     *    WRITE(IUIHM,*)' Before GWF2GHB7U1RP-stress period: ',KPER
        IF(GHB_active) CALL GWF2GHB7U1RP(GHB_unit)
        IF(IUIHM.GT.0)
     *    WRITE(IUIHM,*)' Before GWF2RCH8U1RP-stress period: ',KPER
        IF(RCH_active) CALL GWF2RCH8U1RP(RCH_unit,RTS_unit,KPER)
        
!        IF(RES_active) CALL GWF2RES7U1RP(RES_unit)
        IF(IUIHM.GT.0)
     *    WRITE(IUIHM,*)' Before GWF2STR7U1RP-stress period: ',KPER
        IF(STR_active) CALL GWF2STR7U1RP(STR_unit)
        IF(IUIHM.GT.0)
     *    WRITE(IUIHM,*)' Before GWF2CHD7U1RP-stress period: ',KPER
        IF(CHD_active) CALL GWF2CHD7U1RP(CHD_unit)
        IF(IUIHM.GT.0)
     *    WRITE(IUIHM,*)' Before GWF2SFR7U1RP-stress period: ',KPER
        IOUTS = IOUT
        IF(SFR_active) CALL GWF2SFR7U1RP(SFR_unit,GWT_unit,
     1                                   LAKE_unit,KKPER,NSOL,IOUTS)
        IF(IUIHM.GT.0)
     *    WRITE(IUIHM,*)' Before GWF2LAK7U1RP-stress period: ',KPER
        IF(LAKE_active) CALL GWF2LAK7U1RP(LAKE_unit,BCF_unit,
     1                     GWT_unit,LPF_unit,SFR_unit,
     2                     KKPER,NSOL,IOUTS)
        IF(UZF_active) CALL GWF2UZF1RP(UZF_unit,KKPER)
!       IF (AG_active) CALL GWF2AG7RP(AG_unit,SFR_unit,KKPER)
        IF(IUIHM.GT.0)
     *    WRITE(IUIHM,*)' Before GWF2GAG7U1RP-stress period: ',KPER
        IF(GAGE_active.AND.KKPER.EQ.1) CALL GWF2GAG7U1RP(GWT_unit,
     1             LAKE_unit,UZF_unit,NSOL)
        IF(IUIHM.GT.0)
     *    WRITE(IUIHM,*)' Before GWF2ETS8U1RP-stress period: ',KPER
        IF(ETS_active) CALL GWF2ETS8U1RP(ETS_unit)
        IF(IUIHM.GT.0)
     *    WRITE(IUIHM,*)' Before GWF2DRT8U1RP-stress period: ',KPER
        IF(DRT_active) CALL GWF2DRT8U1RP(DRT_unit)
!        IF(MNW2_active) CALL GWF2MNW27RP(MNW2_unit,KKPER,PCG_unit,
!     +                                   GWT_unit)
!        IF(MNWI_active.AND.KKPER.EQ.1) CALL GWF2MNW2I7RP(MNWI_unit,
!     1                     0)
        IF(QRT_active) CALL GWF2QRT8U1RP(QRT_unit)
C---------SET SNEWIM FOR DUAL POROSITY FLOW IF NEEDED        
        IF(IBS_unit.GT.0 .AND. KPER.GT.1)THEN
          IF(ISSFLG(KPER-1).EQ.1.AND.ISSFLG(KPER). EQ.0)THEN   
            CALL GWF2DPF1RP !SET SNEWIM 
          ENDIF
        ENDIF 
C-------------------------------------------------------------------------------
C---------TRANSPORT INPUT
        IF(IUIHM.GT.0)
     *    WRITE(IUIHM,*)' Before GWT2PCB1RP-stress period: ',KPER
        IF(PCB_active) CALL GWT2PCB1RP(PCB_unit,KPER)
C----------------------------------------------------------------------------------
C
        IF ( GSFLOW_flag==ACTIVE .AND. ISSFLG(KPER).EQ.0 )
     1                   CALL ZERO_SPECIFIED_FLOWS(LAKE_unit,SFR_unit)
 9003 FORMAT (' Time steps must be equal: PRMS dtsec = ', F0.4,
     1        ' MODFLOW delt =', F12.4, ' Mft_to_sec = ', F0.4)
      END SUBROUTINE MFUSG_RDSTRESS
C     
C
!     ******************************************************************
!     DETERMINE THE STRESS PERIOD FOR THE CURRENT TIMESTEP
!     ******************************************************************
      INTEGER FUNCTION GET_KPER()
      USE GLOBAL, ONLY: NPER
      USE GSFMODFLOW, ONLY: Stress_dates, KPER
      USE PRMS_MODULE, ONLY: Start_year, Start_month, Start_day,
     1    Nowyear, Nowmonth, Nowday
      use prms_utils, only: compute_julday
      IMPLICIT NONE
      INTRINSIC :: DBLE
! Local Variables
      INTEGER :: KPERTEST, now
!     ------------------------------------------------------------------
      GET_KPER = -1
      now = compute_julday(Nowyear, Nowmonth, Nowday)
      KPERTEST = 1
      IF ( KPER > KPERTEST ) KPERTEST = KPER
!
!     If called from init, then "now" isn't set yet.
!     Set "now" to model start date.
      IF ( now<2 )
     &     now = compute_julday(Start_year, Start_month, Start_day)
      IF ( now<Stress_dates(KPERTEST) )
     &     STOP 'ERROR, now<stress period time'
      IF ( now>Stress_dates(NPER) ) THEN
        GET_KPER = NPER
      ELSEIF ( now<Stress_dates(KPER+1) ) THEN
        GET_KPER = KPER
      ELSE
        GET_KPER = KPER + 1
      ENDIF

      END FUNCTION GET_KPER

!***********************************************************************
!     READ AND PREPARE INFORMATION FOR STRESS PERIOD.
!***********************************************************************
      SUBROUTINE SET_STRESS_DATES()
      USE PRMS_CONSTANTS, ONLY: DEBUG_less, MODFLOW,
     &    ERROR_restart, ERROR_time
      USE PRMS_MODULE, ONLY: Init_vars_from_file, Kkiter, Model,
     &    Start_year, Start_month, Start_day, Print_debug
      use prms_utils, only: compute_julday, error_stop
      USE GLOBAL, ONLY: NPER, ISSFLG, PERLEN, NSTP
      USE GSFMODFLOW, ONLY: Modflow_skip_time, Modflow_skip_stress,
     &    Modflow_time_in_stress, Stress_dates, Modflow_time_zero,
     &    Steady_state, KPER, KSTP, Mft_to_days,
     &    Modflow_skip_time_step, ICNVG
      use GSFIUNIT, only: OC_unit, IRED_unit
      USE GWFBASMODULE, ONLY: TOTIM
!      USE OBSBASMODULE, ONLY: OBSTART,ITS
      IMPLICIT NONE
      ! Functions
      EXTERNAL :: GWF2BAS7OC !,RESTART1READ
      INTRINSIC :: INT, DBLE
! Local Variables
      INTEGER :: i, n, nstress, start_jul, mfstrt_jul
      DOUBLE PRECISION :: kstpskip, plen, time
!***********************************************************************
      IF ( Print_debug>DEBUG_less )
     &     PRINT ( '(/, A, I5,2("/",I2.2))' ), 'modflow_time_zero:',
     &  Modflow_time_zero(1), Modflow_time_zero(2), Modflow_time_zero(3)
      ALLOCATE ( Stress_dates(NPER+1) )
      Stress_dates = 0
      Stress_dates(1) = compute_julday(Modflow_time_zero(1),
     &                  Modflow_time_zero(2), Modflow_time_zero(3))
      mfstrt_jul = Stress_dates(1)

      ! determine julian day
      start_jul = compute_julday(Start_year, Start_month, Start_day)

      IF ( mfstrt_jul>start_jul ) THEN
        PRINT *, 'ERROR, modflow_time_zero > start_time',
     &           mfstrt_jul, start_jul
        ERROR STOP ERROR_time
      ENDIF

      IF ( mfstrt_jul==start_jul .AND. Init_vars_from_file==1 .AND.
     &     ISSFLG(1)==1 ) STOP
     &    'ERROR, modflow_time_zero = start_time for restart'//
     &    ' simulation with steady state as first stress period'

      IF ( Mft_to_days>1.0D0 ) PRINT *, 'CAUTION, MF time step /= 1 day'

      IF ( Model==MODFLOW ) PRINT *, ' '
      TOTIM = 0.0D0
      KPER = 0
      KSTP = 0
      Steady_state = 0
      ! run steady state and load Stress_dates array (Julian days)
      DO i = 1, NPER
        plen = PERLEN(i)*Mft_to_days
        IF ( ISSFLG(i)==1 ) THEN
          IF ( i/=1 .AND. Model/=MODFLOW )
     &         CALL error_stop('only first time step can be SS',
     &                         ERROR_time)
          Stress_dates(i) = Stress_dates(i) - INT( plen )
          KPER = 1
          CALL MFUSG_RDSTRESS()
          IF ( Init_vars_from_file==0 ) THEN
            Steady_state = 1
            CALL MFUSG_RUN()    ! ITERATE TO SOLVE GW-SW SOLUTION FOR SS
            Steady_state = 0
 !           TOTIM = plen !RGN 9/4/2018 TOTIM needs to stay in MF time units
            TOTIM = PERLEN(i)  !RGN 9/4/2018 TOTIM needs to stay in MF time units
            IF ( ICNVG==0 ) THEN
              PRINT 222, KKITER
            ELSE
              PRINT 223, KKITER
            ENDIF
          ELSE ! call OC as SS is skipped
            CALL GWF2BAS7OC(1,1,1,OC_unit)  !assumes only SP1 can be SS
          ENDIF
        ENDIF
        Stress_dates(i+1) = Stress_dates(i) + INT( plen )
      ENDDO
 222  FORMAT ( /, 'Steady state simulation did not converge ', I0)
 223  FORMAT ( /, 'Steady state simulation successful, used ', I0,
     &         ' iterations')

      Modflow_skip_stress = 0
      Modflow_skip_time_step = 0
      Modflow_skip_time = DBLE( start_jul - mfstrt_jul )
      Modflow_time_in_stress = Modflow_skip_time
      IF ( Modflow_skip_time>0.0D0 ) THEN
        kstpskip = 0.0D0
        time = 0.0D0
        DO i = 1, NPER
          IF ( ISSFLG(i)/=1 ) time = time + PERLEN(i)*Mft_to_days
          IF ( time<=Modflow_skip_time ) THEN     !RGN
!          IF ( time<Modflow_skip_time ) THEN   !RGN
            Modflow_skip_stress = i
            kstpskip = kstpskip + PERLEN(i)*Mft_to_days
            Modflow_skip_time_step = Modflow_skip_time_step + NSTP(i)
          ELSE
            EXIT
          ENDIF
        ENDDO
!        Modflow_time_in_stress = Modflow_time_in_stress - time   !RGN
        Modflow_time_in_stress = Modflow_skip_time - kstpskip
        IF ( Modflow_time_in_stress<0.0D0 ) Modflow_time_in_stress=0.0D0
        ! skip stress periods from modflow_time_zero to start_time
        IF ( Modflow_skip_stress - ISSFLG(1) == 0 ) THEN
          KPER = 1
          IF ( ISSFLG(1)==0 ) CALL MFUSG_RDSTRESS()
        ELSE
          nstress = INT( Modflow_skip_stress ) - ISSFLG(1)
          DO i = 1, nstress   !RGN because SP1 already read if SS during first period.
            KPER = KPER + 1 ! set to next stress period
            IF ( ISSFLG(KPER) == 0 ) CALL MFUSG_RDSTRESS()
            n = NSTP(KPER)
            IF ( i==nstress ) n = INT( Modflow_time_in_stress )
            DO KSTP = 1, n
              CALL GWF2BAS7OC(KSTP,KPER,1,OC_unit)  !RGN 4/4/2018 skip through OC file
            END DO
          ENDDO
        ENDIF
        TOTIM = TOTIM + INT( Modflow_skip_time/Mft_to_days ) ! TOTIM includes SS time as set above, rsr
      ELSEIF ( Init_vars_from_file==0 .AND. ISSFLG(1)/=1) THEN
        !start with TR and no restart and no skip time
        KPER = KPER + 1 ! set to next stress period
        ! MODFLOW-only reads each period from MFUSG_RUN. Reading it
        ! here as well consumes a one-period stress file before run.
        IF ( Model/=MODFLOW ) CALL MFUSG_RDSTRESS()
      ENDIF
      KSTP = INT( Modflow_time_in_stress ) ! caution, in days
      Modflow_skip_time_step = Modflow_skip_time_step + KSTP ! caution, in days

      ! read restart files to Modflow_time_in_stress
      IF ( Init_vars_from_file>0 ) THEN
        IF ( IRED_unit==0 ) THEN
          PRINT 111
          CALL error_stop('Restart option active and no restart file'//
     +                    'listed in Name File. Model stopping.',
     +                    ERROR_restart)
        ENDIF
!        CALL RESTART1READ()
      END IF
!      OBSTART = Modflow_skip_time_step
!      ITS = OBSTART
  111 FORMAT('Restart option active and no restart file listed in Name',
     +       ' file, simulation stopping ')
      END SUBROUTINE SET_STRESS_DATES
!
!***********************************************************************
!     Zero SFR and LAK arrays for specified precipitation, ET and runoff.
!     For GSFLOW simulations only.
!***********************************************************************
      SUBROUTINE ZERO_SPECIFIED_FLOWS(Iunitlak,Iunitsfr)
      USE PRMS_CONSTANTS, ONLY: DEBUG_minimum
      USE PRMS_MODULE, ONLY: Print_debug
      USE GWFSFRMODULE, ONLY: NSTRM, STRM
      USE GWFLAKMODULE, ONLY: PRCPLK, EVAPLK, RNF, WTHDRW, NLAKES
      use GSFIUNIT, only: SFR_active, LAKE_active
      IMPLICIT NONE
! Arguments
      INTEGER, INTENT(IN) :: Iunitlak, Iunitsfr
      INTRINSIC :: ABS, SNGL
! Local Variables
      INTEGER :: i, j
      REAL :: TESTSFR, TESTLAK
!***********************************************************************
! Zero SFR flows (RUNOFF, ETSW, and PPTSW)
      TESTSFR = 0.0
      TESTLAK = 0.0
      IF ( SFR_active ) THEN
        DO i = 1, NSTRM
          DO j = 12,14
            TESTSFR = TESTSFR + ABS(STRM(j,i))
            STRM(j,i) = 0.0
          END DO
        END DO
        IF ( TESTSFR>1.0 ) THEN
          IF ( Print_debug>DEBUG_minimum ) PRINT 10
        END IF
      END IF
! Zero LAK flows (PPT, EVAP, RUNOFF, SP.WITHDRAWL).
      IF ( LAKE_active ) THEN
        DO i = 1, NLAKES
          TESTLAK = TESTLAK + SNGL(ABS(PRCPLK(i)) + ABS(EVAPLK(i))) +
     +              ABS(RNF(i)) + ABS(WTHDRW(i))
          IF ( TESTLAK>1.0 ) EXIT
        END DO
        PRCPLK = 0.0D0
        EVAPLK = 0.0D0
        RNF = 0.0
        WTHDRW = 0.0
        IF ( TESTLAK>1.0 ) THEN
          IF ( Print_debug>DEBUG_minimum ) PRINT 11
        END IF
      END IF

   10 FORMAT(/, '***WARNING***', /,
     +       'Non-zero values were specified for precipitation,',/,
     +       'streamflow, and ET for streams in MODFLOW input files.',/,
     +       'These values are set to zero for GSFLOW ',
     +       'simulations', /)
   11 FORMAT(/, '***WARNING***', /,
     +       'Non-zero values were specified for precipitation,',/,
     +       'streamflow, ET, and Sp.Flow for lakes in MODFLOW',/,
     +       'input files. These values are set to zero',/,
     +       'for GSFLOW simulations.', /)

      END SUBROUTINE ZERO_SPECIFIED_FLOWS

!***********************************************************************
! Set cell values
!***********************************************************************
!      SUBROUTINE set_cell_values()
!      USE PRMS_CONSTANTS, ONLY: NEARZERO, ERROR_dim
!      USE GLOBAL, ONLY: NROW, NCOL, DELR, DELC
!      USE GSFMODFLOW, ONLY: Cellarea, Gwc_col, Gwc_row
!      USE PRMS_MODULE, ONLY: Ngwcell
!      use prms_utils, only: error_stop
!      IMPLICIT NONE
!! Local Variables
!      INTEGER :: i, irow, icell, icol, ierr
!!***********************************************************************
!      IF ( NROW*NCOL/=Ngwcell ) THEN
!        PRINT *, '       dimension ngwcell not equal to NROW*NCOL',
!     &           Ngwcell, NROW, NCOL
!        CALL error_stop('Check for use of correct Parameter File',
!     &                  ERROR_dim)
!      ENDIF
!
!      ierr = 0
!      irow = 1
!      DO i = 1, Ngwcell, NCOL
!        icell = i
!        DO icol = 1, NCOL
!          Gwc_col(icell) = icol
!          Gwc_row(icell) = irow
!          Cellarea(icell) = DELR(icol)*DELC(irow)
!          IF ( Cellarea(i)<NEARZERO ) THEN
!            PRINT *, 'Cellarea = 0.0, irow, icol', irow, icol
!            ierr = 1
!          ENDIF
!          icell = icell + 1
!        ENDDO
!        irow = irow + 1
!      ENDDO
!      IF ( ierr==1 )
!     &     STOP 'ERROR, with DELR and DELC for computing cellarea'
!
!      END SUBROUTINE set_cell_values

!***********************************************************************
! Set MODFLOW time factors
!***********************************************************************
      SUBROUTINE SETMFTIME()
      USE PRMS_CONSTANTS, ONLY: ERROR_control, ERROR_modflow
      use PRMS_CONTROL_FILE, only: control_integer_array
      USE PRMS_MODULE, ONLY: Starttime
      use prms_utils, only: error_stop
      USE GSFMODFLOW, ONLY: Mft_to_sec, Mft_to_days, Modflow_time_zero,
     &                      Name_cmdline
      USE GLOBAL, ONLY: ITMUNI
      IMPLICIT NONE
      INTRINSIC :: SNGL
! Local Variables
      INTEGER :: j
!***********************************************************************
      ! get modflow_time_zero and determine julian day
      IF ( Name_cmdline == 0 ) THEN
        DO j = 1, 6
          IF ( control_integer_array(Modflow_time_zero(j),
     &         j, 'modflow_time_zero')/=0 ) THEN
            PRINT *, 'ERROR, modflow_time_zero, index:', j,
     &               'value: ', Modflow_time_zero(j)
            ERROR STOP ERROR_control
          ENDIF
          IF ( j==1 ) THEN
            IF ( Modflow_time_zero(1)<0 ) THEN
              Modflow_time_zero = Starttime
              PRINT '(/, A)',
     &     'WARNING, modflow_time_zero not specified, set to start_time'
              EXIT
            ENDIF
          ENDIF
        ENDDO
      ENDIF
      IF ( ITMUNI==1 ) THEN
! Modflow in seconds
        Mft_to_sec = 1.0D0
      ELSEIF ( ITMUNI==2 ) THEN
! Modflow in minutes
        Mft_to_sec = 60.0D0
      ELSEIF ( ITMUNI==3 ) THEN
! Modflow in hours
        Mft_to_sec = 3600.0D0
      ELSEIF ( ITMUNI==4 ) THEN
! Modflow in days
        Mft_to_sec = 86400.0D0
      ELSEIF ( ITMUNI==5 ) THEN
! Modflow in years
!DANGER, not all years have 365 days
        Mft_to_sec = 86400.0D0*365.0D0
      ELSE
        CALL error_stop('invalid MODFLOW Time Unit', ERROR_modflow)
      ENDIF
      Mft_to_days = Mft_to_sec/86400.0D0
      END SUBROUTINE SETMFTIME

!***********************************************************************
! Set conversion factors to go to and from PRMS and MF units
!***********************************************************************
      SUBROUTINE SETCONVFACTORS()
      USE PRMS_CONSTANTS, ONLY: FT2_PER_ACRE, MODFLOW, ERROR_modflow,
     &                          OFF
      USE PRMS_MODULE, ONLY: Nhrucell, Model, GSFLOW_flag
      use prms_utils, only: error_stop
      USE GLOBAL, ONLY: ITMUNI, LENUNI, IOUT
      USE GWFBASMODULE, ONLY: DELT
      USE GSFMODFLOW, ONLY: Mft_to_sec, MFQ_to_inch_acres,
     &    Mfl2_to_acre, Mfl3_to_ft3, Mfl_to_inch, Sfr_conv,
     &    Acre_inches_to_mfl3, Mfl3t_to_cfs, Mfl_to_inch_delt !,
!     &    Mfvol2inch_conv, Mfq2inch_conv
      IMPLICIT NONE
! Local Variables
      REAL :: inch_to_mfl
      INTEGER :: i
!***********************************************************************
      IF ( LENUNI<1 .OR. ITMUNI<1 .OR. LENUNI>3 .OR. ITMUNI>6 ) THEN
        IF ( (Model==MODFLOW) .AND. (LENUNI==0.OR.ITMUNI==0) ) RETURN
        WRITE ( IOUT, 9001 ) LENUNI, ITMUNI
        PRINT 9001, LENUNI, ITMUNI
        ERROR STOP ERROR_modflow
      ENDIF

      IF ( LENUNI==1 ) THEN
! Modflow in feet
        inch_to_mfl = 1.0/12.0
        Mfl2_to_acre = 1.0D0
        Mfl3_to_ft3 = 1.0D0

      ELSEIF ( LENUNI==2 ) THEN
! Modflow in meters
        inch_to_mfl = 0.0254
        Mfl2_to_acre = 3.280839895D0*3.280839895D0
        Mfl3_to_ft3 = 3.280839895D0**3.0D0

      ELSEIF ( LENUNI==3 ) THEN
! Modflow in centimeters
        inch_to_mfl = 2.54
        Mfl2_to_acre = 328.0839895D0 * 328.0839895D0
        Mfl3_to_ft3 = 328.0839895D0**3.0D0
      ELSE
        CALL error_stop('invalid MODFLOW Length unit', ERROR_modflow)
      ENDIF
      Mfl_to_inch = DBLE( 1.0/inch_to_mfl )
      Mfl_to_inch_delt = Mfl_to_inch*DELT
      Mfl2_to_acre = Mfl2_to_acre/FT2_PER_ACRE
      !inch_to_mfl_t = inch_to_mfl/SNGL(DELT)  ! will need to move if DELT allowed to change
      MFQ_to_inch_acres = Mfl2_to_acre * Mfl_to_inch_delt
      ! MF discharge (Rate L/T) to PRMS inches (depth L)

      Sfr_conv = Mft_to_sec/Mfl3_to_ft3
      Mfl3t_to_cfs = Mfl3_to_ft3/Mft_to_sec
! inch over basin (acres) conversion to modflow length cubed
      Acre_inches_to_mfl3 = FT2_PER_ACRE/(Mfl3_to_ft3*12.0D0)

      IF ( GSFLOW_flag==OFF ) RETURN

      DO i = 1, Nhrucell
        ! MF volume to PRMS inches
        !Mfvol2inch_conv(i) = SNGL(Mfl_to_inch)/Cellarea(Gvr_cell_id(i))
        ! MF discharge to PRMS inches
        ! note DELT may change during simulation at some point, so this will need to go in MFNWT_RDSTRESS
        !Mfq2inch_conv(i) = DBLE( Mfvol2inch_conv(i) ) * DELT
        ! PRMS inches in a gravity-flow reservoir to MF rate
      ENDDO

 9001 FORMAT (' Units are undefined. LENUNI and ITMUNI must be > 0', /,
     +        ' Lenuni = ', I0, '; Itmuni = ', I0)

      END SUBROUTINE SETCONVFACTORS

!***********************************************************************
!     gsflow_modflow_restart - write or read restart file
!***********************************************************************
      SUBROUTINE gsflow_modflow_restart(In_out)
      USE PRMS_CONSTANTS, ONLY: DEBUG_minimum, SAVE_INIT, OFF
      USE PRMS_MODULE, ONLY: Restart_outunit, Restart_inunit,
     &                       Print_debug, text_restart_flag
      use prms_utils, only: check_restart
      USE GSFMODFLOW, ONLY: MODNAME, Modflow_time_zero
      USE GWFBASMODULE, ONLY: DELT
      IMPLICIT NONE
      ! Argument
      INTEGER, INTENT(IN) :: In_out
      ! Local Variables
      CHARACTER(LEN=14) :: module_name
      INTEGER :: MF_time_zero(6)
!***********************************************************************
      IF ( In_out==SAVE_INIT ) THEN
        IF ( text_restart_flag==OFF ) THEN
          WRITE ( Restart_outunit ) MODNAME
          WRITE ( Restart_outunit ) DELT, Modflow_time_zero
        ELSE
          WRITE ( Restart_outunit, * ) MODNAME
          WRITE ( Restart_outunit, * ) DELT, Modflow_time_zero
        ENDIF
      ELSE
        IF ( text_restart_flag==OFF ) THEN
          READ ( Restart_inunit ) module_name
          CALL check_restart(MODNAME, module_name)
          READ ( Restart_inunit ) DELT, MF_time_zero
        ELSE
          READ ( Restart_inunit, * ) module_name
          CALL check_restart(MODNAME, module_name)
          READ ( Restart_inunit, * ) DELT, MF_time_zero
        ENDIF
        IF ( Print_debug>DEBUG_minimum ) PRINT 4,
     &       'modflow_time_zero of Restart File:', MF_time_zero(1),
     &       MF_time_zero(2), MF_time_zero(3), MF_time_zero(4),
     &       MF_time_zero(5), MF_time_zero(6)
    4   FORMAT (/, A, I5, 2('/',I2.2), I3.2, 2(':', I2.2) )
      ENDIF
      END SUBROUTINE gsflow_modflow_restart

!***********************************************************************
! Set and check package flags for IUNIT from CUNIT
!***********************************************************************
      SUBROUTINE CHECK_IUNIT(NIUNIT,IUNIT)
      USE PRMS_CONSTANTS, ONLY: ACTIVE, OFF, ERROR_modflow
      USE PRMS_MODULE, ONLY: Have_lakes, GSFLOW_flag
      use prms_utils, only: error_stop
      USE GSFIUNIT
      IMPLICIT NONE
      integer, intent(in) :: NIUNIT
      integer, intent(in) :: IUNIT(NIUNIT)
! Local Variables
      INTEGER :: ierr
!***********************************************************************
      ierr = 0
      BCF_unit = IUNIT(1)
      BCF_active = BCF_unit > 0
      WELL_unit = IUNIT(2)
      WELL_active = WELL_unit > 0
      DRN_unit = IUNIT(3)
      DRN_active = DRN_unit > 0
      RIV_unit = IUNIT(4)
      RIV_active = RIV_unit > 0
      EVT_unit = IUNIT(5)
      EVT_active = EVT_unit > 0
      EVS_unit = IUNIT(6)
      EVS_active = EVS_unit > 0
      GHB_unit = IUNIT(7)
      GHB_active = GHB_unit > 0
      RCH_unit = IUNIT(8)
      RCH_active = RCH_unit > 0
      RTS_unit = IUNIT(9)
!      RTS_active = RTS_unit > 0
      TIB_unit = IUNIT(10)
      TIB_active = TIB_unit > 0
      DPF_unit = IUNIT(11)
      DPF_active = DPF_unit > 0
      OC_unit = IUNIT(12)
!      OC_active = OC_unit > 0
      SMS_unit = IUNIT(13)
      SMS_active = SMS_unit > 0
      PCB_unit = IUNIT(14)
      PCB_active = PCB_unit > 0
      BCT_unit = IUNIT(15)
      BCT_active = BCT_unit > 0
      FHB_unit = IUNIT(16)
      FHB_active = FHB_unit > 0
      RES_unit = IUNIT(17)
      RES_active = RES_unit > 0
      STR_unit = IUNIT(18)
      STR_active = STR_unit > 0
      CHD_unit = IUNIT(20)
      CHD_active = CHD_unit > 0
      HFB_unit = IUNIT(21)
      HFB_active = HFB_unit > 0
      LAKE_unit = IUNIT(22)
      LAKE_active = LAKE_unit > 0
      Have_lakes = OFF
      IF ( LAKE_active ) Have_lakes = ACTIVE
      LPF_unit = IUNIT(23)
      LPF_active = LPF_unit > 0
      DIS_unit = IUNIT(24)
!      DIS_active = DISU_unit > 0
      DISU_unit = IUNIT(25)
!      DISU_active = DISU_unit > 0
      PVAL_unit = IUNIT(26)
      PVAL_active = PVAL_unit > 0
      SGB_unit = IUNIT(27)
      SGB_active = SGB_unit > 0
      HOB_unit = IUNIT(28)
      HOB_active = HOB_unit > 0
      CLN_unit = IUNIT(29)
      CLN_active = CLN_unit > 0
      DPT_unit = IUNIT(30)
      DPT_active = DPT_unit > 0
      ZONE_unit = IUNIT(31)
!      ZONE_active = ZONE_unit > 0
      MULT_unit = IUNIT(32)
!      MULT_active = MULT_unit > 0
      DROB_unit = IUNIT(33)
      DROB_active = DROB_unit > 0
      RVOB_unit = IUNIT(34)
      RVOB_active = RVOB_unit > 0
      GBOB_unit = IUNIT(35)
      GBOB_active = GBOB_unit > 0
      GNC_unit = IUNIT(36)
      GNC_active = GNC_unit > 0
      DDF_unit = IUNIT(37)
      DDF_active = DDF_unit > 0
      CHOB_unit = IUNIT(38)
      CHOB_active = CHOB_unit > 0
      ETS_unit = IUNIT(39)
      ETS_active = ETS_unit > 0
      DRT_unit = IUNIT(40)
      DRT_active = DRT_unit > 0
      QRT_unit = IUNIT(41)
      QRT_active = QRT_unit > 0
      SFR_unit = IUNIT(44)
      SFR_active = SFR_unit > 0
      MDT_unit = IUNIT(45)
      MDT_active = MDT_unit > 0
      GAGE_unit = IUNIT(46)
      GAGE_active = GAGE_unit > 0
      SYF_unit = IUNIT(48)
      SYF_active = SYF_unit > 0
      MNW2_unit = IUNIT(51)
      MNW2_active = MNW2_unit > 0
      MNWI_unit = IUNIT(52)
      MNWI_active = MNWI_unit > 0
      SUB_unit = IUNIT(54)
      SUB_active = SUB_unit > 0
      UZF_unit = IUNIT(55)
      UZF_active = UZF_unit > 0
      IF ( RCH_active .AND. UZF_active ) THEN
        WRITE(*,*) 'ERROR, name file lists both RCH and UZF.'
        WRITE(*,*) 'GSFLOW-USG applies infiltration with one of them.'
        CALL USTOP('RCH and UZF are both active')
      END IF
      GWM_unit = IUNIT(56)
      GWM_active = GWM_unit > 0
      TVM_unit = IUNIT(64)
      TVM_active = TVM_unit > 0
      AG_unit = IUNIT(66)
      AG_active = AG_unit > 0
      IWRT_unit = IUNIT(68)
      IWRT_active = IWRT_unit > 0
      IRED_unit = IUNIT(69)
      IRED_active = IRED_unit > 0
      STOB_unit = IUNIT(74)
      STOB_active = STOB_unit > 0
      GWT_unit = IUNIT(75)
      GWT_active = GWT_unit > 0
      PCG_unit = IUNIT(76)
      PCG_active = PCG_unit > 0
      LMG_active = .FALSE.
      PCGN_active = .FALSE.
      GFD_active = .FALSE.
      GMG_active = .FALSE.
      IBS_unit = IUNIT(11)
      IBS_active = IBS_unit > 0

! Packages not available in USG or GSFLOW
      IF ( GWM_active ) THEN
        PRINT *, 'gwm Package not supported'
        ierr = 1
      ENDIF
!      IF ( UZF_unit==0 .AND. GSFLOW_flag==ACTIVE ) THEN
!        PRINT *, 'GSFLOW requires UZF Package'
!        ierr = 1
!      ENDIF

      IF ( LMG_active ) THEN
        PRINT *, 'LMG Package not supported'
        ierr = 1
      ENDIF
      IF ( GFD_active ) THEN
        PRINT *, 'gfd Package not supported'
        ierr = 1
      ENDIF
      IF ( GWT_active ) THEN
        PRINT *, 'gwt Package not supported'
        ierr = 1
      ENDIF
      IF ( GMG_active ) THEN
        PRINT *, 'GMG Package not supported'
        ierr = 1
      ENDIF
      IF ( GWM_active ) THEN
        PRINT *, 'gwm Package not supported'
        ierr = 1
      ENDIF
      IF ( CFP_active ) THEN
        PRINT *, 'cfp Package not supported'
        ierr = 1
      ENDIF
      IF ( PCGN_active ) THEN
        PRINT *, 'PCGN Package not supported'
        ierr = 1
      ENDIF
      IF ( IUNIT(61)>0 ) THEN
        PRINT *, 'FMP Package not supported'
        ierr = 1
      ENDIF
!      IF ( UZF_active .AND. GSFLOW_flag==ACTIVE ) THEN
!        PRINT *, 'GSFLOW requires UZF Package'
!        ierr = 1
!      ENDIF
      !IF ( AG_active .AND. AG_flag == ACTIVE ) THEN
      !  PRINT *, 'GSFLOW with PRMS agriculture requires the AG Package'
      !   PRINT *, 'WARNING, soilzone_ag active and AG Package inactive'
      !  ierr = 1
      !ENDIF

! Packages available but not in GSFLOW
      IF ( GSFLOW_flag==ACTIVE ) THEN
        IF ( DRN_active ) THEN
          PRINT *, 'DRN Package not supported'
          ierr = 1
        ENDIF
        IF ( RIV_active ) THEN
          PRINT *, 'RIV Package not supported'
          ierr = 1
        ENDIF
!        IF ( EVT_active ) THEN
!          PRINT *, 'EVT Package not supported'
!          ierr = 1
!        ENDIF
!        IF ( RCH_active ) THEN
!          PRINT *, 'RCH Package not supported'
!          ierr = 1
!        ENDIF
        IF ( RES_active ) THEN
          PRINT *, 'RES Package not supported'
          ierr = 1
        ENDIF
        IF ( STR_active ) THEN
          PRINT *, 'STR Package not supported'
          ierr = 1
        ENDIF
!        IF ( ETS_active ) THEN
!          PRINT *, 'ETS Package not supported'
!          ierr = 1
!        ENDIF
        IF ( DRT_active ) THEN
          PRINT *, 'DRT Package not supported'
          ierr = 1
        ENDIF
      ENDIF
!        IF ( SUB_active ) THEN
!          PRINT *, 'SUB Package not supported'
!          ierr = 1
!        ENDIF
!        IF ( DROB_active ) THEN
!          PRINT *, 'OBS DRN Package not supported'
!          ierr = 1
!        ENDIF
!        IF ( RVOB_active ) THEN
!          PRINT *, 'OBS RIV Package not supported'
!          ierr = 1
!        ENDIF
!        IF ( STOB_active ) THEN
!          PRINT *, 'OBS STR Package not supported'
!          ierr = 1
!        ENDIF
!      IF ( GWT_active ) THEN
!        PRINT *, 'gwt Package not supported'
!        ierr = 1
!      ENDIF
      IF ( ierr==1 ) CALL error_stop('INVALID PACKAGE SELECTION',
     &                               ERROR_modflow)

      END SUBROUTINE CHECK_IUNIT

