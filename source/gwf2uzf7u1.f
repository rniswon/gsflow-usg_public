
C
C
C     ******************************************************************
C     SIMULATE ET
C     ******************************************************************
      subroutine simuzet(etopt,smoothet,hh,s,x,c,trhs,thcof,dET,gwet)
      implicit none
      double precision, intent(in) :: hh,s,x,c,smoothet
      double precision, intent(inout) :: trhs,thcof,dET,gwet
      integer, intent(in) :: etopt
      external :: etlinear
      external :: etnonlinear
      double precision :: etlinear
      double precision :: etnonlinear
      gwet = 0.0d0
      trhs = 0.0d0
      thcof = 0.0d0
      dET = 0.0d0
      IF ( ETOPT.EQ.1 ) THEN
        gwet = etlinear(smoothet,hh,s,x,c,trhs,thcof,dET)
      ELSE IF ( ETOPT.EQ.2 ) THEN
        gwet = etnonlinear(smoothet,hh,s,x,c,trhs,thcof,dET)
      END IF
      END subroutine simuzet
!
      double precision function etlinear(smoothet,hh,s,x,c,trhs,
     +                                   thcof,dET)
      implicit none
      double precision, intent(in) :: hh,s,x,c,smoothet
      double precision, intent(inout) :: trhs,thcof,dET
! local
      double precision etgw
!
! Between ET surface and extintion depth
      IF ( hh.GT.(s-x) .AND. hh.LT.s ) THEN
        etgw = (c*(hh-(s-x))/x)
        IF ( etgw.GT.c ) THEN
          etgw = c
          trhs = etgw
        ELSE
          trhs = c - c*s/x
          thcof = -c/x
          etgw = trhs-(thcof*hh)
        END IF
! Above land surface
      ELSE IF ( hh.GE.s ) THEN
        trhs = c
        etgw = c
! Below extintion depth
       ELSE
         etgw = 0.0d0
       END IF
      etlinear = etgw
      END FUNCTION etlinear
!
      double precision FUNCTION etnonlinear(smoothet,hh,s,x,c,trhs,
     +                                      thcof,dET)
      implicit none
      double precision, intent(in) :: hh,s,x,c,smoothet
      double precision, intent(inout) :: trhs,thcof,dET
! local
      double precision depth,smint,etgw,detdh !,gwet 
      external smoothuz
      double precision smoothuz
!
      depth = hh - (s - x)
      if ( depth.lt.0.0d0 ) depth = 0.0d0
      etgw = c
      detdh = 0.0d0
      smint = smoothet*x
      if ( smint < 1.0d-7 ) depth = 0.0d0
      if ( depth>0.0d0) then
          etgw = etgw*smoothuz(depth,detdh,smint)
      else
          etgw = 0.0d0
      end if
      trhs = etgw
      dET = detdh
      etnonlinear = etgw
      END FUNCTION etnonlinear
!
      DOUBLE PRECISION FUNCTION smoothuz(h,dwdh,smint)
! h is the depth above extinction
! dwdh is the derivative
      IMPLICIT NONE
      DOUBLE PRECISION h, s, aa, bb, x, y, dwdh, smint
      DOUBLE PRECISION cof1, cof2, cof3
      smoothuz = 0.0D0
      s = smint
      x = h
      aa = -6.0d0/(s**3.0d0)
      bb = -6.0d0/(s**2.0d0)
      cof1 = x**2.0D0
      cof2 = -(2.0D0*x)/(s**3.0D0)
      cof3 = 3.0D0/(s**2.0D0)
      y = cof1*(cof2+cof3)
      dwdh = (aa*x**2.0D0-bb*x)
      IF ( x.LE.0.0D0 ) THEN
        y = 0.0D0
        dwdh = 0.0D0
      ELSE IF ( x-s.GT.-1.D-14 ) THEN
        y = 1.0D0
        dwdh = 0.0D0
      END IF
      smoothuz = y
      END FUNCTION smoothuz
! end of et function options
C
C-------SUBROUTINE GWF2UZF7ARu1
      SUBROUTINE GWF2UZF7ARu1(In, Iunitbcf, Iunitlpf, Iunitupw)
C     ******************************************************************
C     ALLOCATE ARRAY STORAGE FOR UNSATURATED FLOW, RECHARGE, AND ET
C     READ AND CHECK VARIABLES THAT REMAIN CONSTANT
!--------REVISED FOR MODFLOW-2005 RELEASE 1.9, FEBRUARY 6, 2012
!rgn------REVISION NUMBER CHANGED TO BE CONSISTENT WITH NWT RELEASE
!rgn------NEW VERSION NUMBER 1.1.5, 9/10/2019
!rgn------NEW VERSION NUMBER 7.1.0, 8/28/2025
C     ******************************************************************
      USE GWFUZFMODULE
      USE GLOBAL,       ONLY: NCOL, NROW, NLAY, IOUT, ITRSS, ISSFLG, 
     +                        IBOUND, IUNSTR, NODLAY, AREA, ITMUNI,
     +                        LENUNI, LAYHDT, LAYNOD, TOP, BOT
      USE GWFBCFMODULE, ONLY: SC1, SC2, LAYCON
!      USE GWFUPWMODULE, ONLY: SC2UPW
      USE GSFIUNIT, ONLY: LMT_active
      IMPLICIT NONE
C     ------------------------------------------------------------------
C     SPECIFICATIONS:
C     ------------------------------------------------------------------
C     ARGUMENTS
C     ------------------------------------------------------------------
      INTEGER, INTENT(IN) :: Iunitbcf, Iunitlpf, Iunitupw
      INTEGER, INTENT(INOUT) :: In 
C     ------------------------------------------------------------------
C     LOCAL VARIABLES
C     ------------------------------------------------------------------
      DOUBLE PRECISION test
      INTEGER istart, istop, lloc, ivol, numactive, ic, ir
      INTEGER ibndflg, ichld, iflgbnd, irhld, isyflg, iuzflg,ncth, 
     +        nlth, nrth, i, kkrch, k, NPP, MXVL
      integer :: N, MXNDUZF_ACT, II, NN, node, nrnc
      REAL r, sy, fkmin, fkmax, range, finc, smooth, AREA_SNGL
      DOUBLE PRECISION :: THICK
      CHARACTER(LEN=200) line
      CHARACTER(LEN=24) aname(9)
      character(len=16)  :: text        = 'UZF'
!      logical :: found
!      character(len=40) :: keyvalue
      DATA aname(1)/' AREAL EXTENT OF UZ FLOW'/
      DATA aname(2)/' ROUTING OVERLAND RUNOFF'/
      DATA aname(3)/' SATURATED WATER CONTENT'/
      DATA aname(4)/'  RESIDUAL WATER CONTENT'/
      DATA aname(5)/'    BROOKS-COREY EPSILON'/
      DATA aname(6)/'    SATURATED VERTICAL K'/
      DATA aname(7)/'    UZ CELL BOTTOM ELEV.'/
      DATA aname(8)/'   INITIAL WATER CONTENT'/
      DATA aname(9)/' LAND SURFACE VERTICAL K'/
C     ------------------------------------------------------------------
      ALLOCATE(NUMCELLS, TOTCELLS, Iseepsupress, IPRCNT, Isavefinf)
      ALLOCATE(Isurfkreject, Ireadsurfk, Iseepreject,ETOFH_FLAG)
      Iseepsupress = 0   ! Iseepsupress = 1 means seepout not calculated
      Ireadsurfk = 0     ! Ireadsurfk = 1 means surfk will be read
      Isurfkreject = 0   ! Infiltration will be rejected using surfk
      Iseepreject = 0    ! Surface leakage will be calculated using surfk
      Isavefinf = 0      ! FINF will not be saved for GSFLOW
      NUMCELLS = NCOL*NROW
      TOTCELLS = NUMCELLS*NLAY
      IPRCNT = 0
      ETOFH_FLAG = 0
      ALLOCATE (LAYNUM(NUMCELLS), MAXCELL)
      ALLOCATE (NUZTOP, IUZFOPT, IRUNFLG, IETFLG, IUZM)
      ALLOCATE (IUZFCB1, IUZFCB2, NTRAIL, NWAV, NSETS, IUZFB22, IUZFB11)
      ALLOCATE (NUZGAG, NUZGAGAR, NUZCL, NUZRW, TOTRUNOFF)
      ALLOCATE (SURFDEP,IGSFLOW, RTSOLUTE)
      ALLOCATE (ITHTIFLG, ITHTRFLG, IETBUD, ETOPT)
      ALLOCATE (INETFLUX,UNITRECH,UNITDIS,SMOOTHET,UZFRESTART)
      INETFLUX = 0
      ITHTIFLG = 0
      ITHTRFLG = 0
      IETBUD = 0
      ETOPT = 1
      MXVL = 0
      NPP = 0
      UNITRECH = 0
      UNITDIS = 0
      LAYNUM = 1  !11/20/2018 From Eric, causes zero access in buff
      SMOOTHET = 0.0D0
      smooth = 0.0
      UZFRESTART = 0
      MAXCELL = 0
C
C1------IDENTIFY PACKAGE AND INITIALIZE.
      WRITE (IOUT, 9001) In
 9001 FORMAT (1X, /' UZF7 -- UNSATURATED FLOW PACKAGE, VERSION 7', 
     +        ', 12/01/2025', /, 9X, 'INPUT READ FROM UNIT ', I0)
C
C2A------COMMENTS/FIRST LINE.
      CALL URDCOM(In, IOUT, line)
      CALL UPARLSTAL(IN,IOUT,LINE,NPP,MXVL)
C
C2B------CHECK FOR KEYWORDS.  
C
      CALL PARSEUZFOPTIONS(In,LINE,text)
C
      if ( Ireadsurfk == 0 .and. Isurfkreject == 1) then
          WRITE(iout,*)
          WRITE(IOUT,'(A)')'WARNING REJECTSURFK SPECIFIED BUT ',
     +                    'NO SURFK SPECIFIED. OPTION IGNORED'
          WRITE(iout,*) 
          Isurfkreject = 0
      end if
!            
      if ( Ireadsurfk == 0 .and. Iseepreject == 1 ) then
          WRITE(iout,*)
          WRITE(IOUT,'(A)')'WARNING SEEPSURFK SPECIFIED BUT ',
     +                     'NO SURFK SPECIFIED. OPTION IGNORED'
          WRITE(iout,*) 
          Iseepreject = 0
      end if
!
      if ( Iseepsupress > 0 .and. Iseepreject == 1 ) then
          WRITE(iout,*)
          WRITE(IOUT,'(A)')'WARNING NOSURFLEAK SPECIFIED BUT ',
     +                     'SEEPSURFK WAS SPECIFIED. SEEPSURFK ',
     +                     'OPTION IGNORED'
          WRITE(iout,*) 
          Iseepreject = 0
      end if
 !
      IF ( INETFLUX.GT.0 ) THEN
        ALLOCATE (FNETEXFIL2(NUMCELLS))
        ALLOCATE(FNETEXFIL1(NUMCELLS), TIMEPRINT)
      ELSE
        ALLOCATE (FNETEXFIL2(1))
        ALLOCATE(FNETEXFIL1(1), TIMEPRINT)
      END IF
!
      lloc = 1
      CALL URWORD(line, lloc, istart, istop, 2, NUZTOP, r, IOUT, In)
      CALL URWORD(line, lloc, istart, istop, 2, IUZFOPT, r, IOUT, In)
      CALL URWORD(line, lloc, istart, istop, 2, IRUNFLG, r, IOUT, In)
      CALL URWORD(line, lloc, istart, istop, 2, IETFLG, r, IOUT, In)
      CALL URWORD(line, lloc, istart, istop, 2, IUZFCB1, r, IOUT, In)
      CALL URWORD(line, lloc, istart, istop, 2, IUZFCB2, r, IOUT, In)
      IUZFB22 = IUZFCB2
      IUZFB11 = IUZFCB1
      NTRAIL = 1
      NSETS = 1
C
C2------READ UNSATURATED FLOW FLAGS WHEN IUZFOPT IS GREATER THAN ZERO.
      IF ( IUZFOPT.GT.0 ) THEN
        CALL URWORD(line, lloc, istart, istop, 2, NTRAIL, r, IOUT, In)
        CALL URWORD(line, lloc, istart, istop, 2, NSETS, r, IOUT, In)
      END IF
      CALL URWORD(line, lloc, istart, istop, 2, NUZGAG, r, IOUT, In)
      i=1
      CALL URWORD(line, lloc, istart, istop, 3, i, SURFDEP, IOUT, In)
!      CALL URWORD(line, lloc, istart, istop, 2, Iseepsupress, r, IOUT, 
!     +            In)
      RTSOLUTE = 0
!      CALL URWORD(line, lloc, istart, istop, 2, RTSOLUTE, r, IOUT, In) !EDM
C EDM a better way is to check if LMT is active, then set RTSOLUTE=1
      IF (LMT_active) RTSOLUTE=1
      allocate ( MXNDUZF )
C3C------READ NUMBER OF RECHARGE NODES IF UNSTRUCTURED AND NRCHOP=2
      IF(IUNSTR.EQ.1)THEN
        CALL URWORD(line, lloc, istart, istop, 2, MXNDUZF, r, IOUT, In)
      ELSE
        MXNDUZF = NUMCELLS
!        MXNDUZF = NODLAY(1)
      ENDIF
      ALLOCATE(USGCELL(MXNDUZF))
      USGCELL = 0
      ALLOCATE (LAYNUMS(MXNDUZF,NLAY))
      LAYNUMS = 0
C
C3------CHECK FOR ERRORS.
      IF ( SURFDEP.LT.ZEROD6 ) SURFDEP = ZEROD6
      surfdep_dble = DBLE( SURFDEP )
      IF ( IUZFOPT.GT.2 ) THEN
        WRITE (IOUT, 9002)
 9002   FORMAT (//' VERTICAL FLOW IN VADOSE ZONE IS ', 
     +          'ACTIVE AND IUZFOPT IS NOT 1 OR 2 '
     +          //, ' PLEASE CHECK INPUT  --  SETTING UZF PACKAGE TO ', 
     +          'INACTIVE'///)
        In = 0
        RETURN
      ELSE IF ( IUZFOPT.LE.0 ) THEN
        WRITE (IOUT, 9003)
 9003   FORMAT (//' UNSATURATED FLOW IN VADOSE ZONE IS IGNORED ', 
     +          //'RECHARGE TO GROUND WATER IS EQUAL TO SPECIFIED ', 
     +          'INFILTRATION RATE MINUS REJECTED RECHARGE'///)
      WRITE (IOUT, 9999)
 9999   FORMAT (//'***WARNING*** IUZFOPT IS ZERO. UNSATURATED  ',/ 
     +          'VARIABLES, EPS, THTS, and THTI ARE NOT READ. ',/ 
     +          'IF ET IS ACTIVE EXTWC IS NOT READ.'///)
      END IF
      IF ( ABS(IUZFOPT).EQ.2 .AND. Iunitbcf.GT.0 ) THEN
        WRITE (IOUT, 9004) IUZFOPT
 9004   FORMAT (//'BCF PACKAGE IS ACTIVE AND IUZFOPT = ', I5, 
     +          ' -- '//' ABSOLUTE VALUE OF IUZFOPT MUST EQUAL 1 ', 
     +          'FOR BCF  --  SETTING UZF PACKAGE TO INACTIVE'///)
        In = 0
        RETURN
      END IF
      IF ( NTRAIL.LT.0 ) THEN
        WRITE (IOUT, 9005)
 9005   FORMAT (//' NUMBER OF TRAILING WAVES IS LESS THAN ZERO'//
     +          ' --SETTING NTRAIL TO A POSITIVE VALUE'///)
        NTRAIL = ABS(NTRAIL)
      END IF
      IF ( NTRAIL.EQ.0 ) THEN
        WRITE (IOUT, 9006)
 9006   FORMAT (//' VERTICAL FLOW IN VADOSE ZONE IS ', 
     +          'ACTIVE AND NUMBER OF TRAILING WAVES IS ZERO  -- '//
     +          ' PLEASE CHECK INPUT  --  SETTING UZF PACKAGE TO ', 
     +          'INACTIVE'///)
        In = 0
        RETURN
      END IF
      IF ( IUZFOPT.GT.0 .AND. NSETS.LT.20 ) THEN
        WRITE (IOUT, 9007)
 9007   FORMAT (//' VERTICAL FLOW THROUGH UNSATURATED ZONE IS ', 
     +          'ACTIVE AND NUMBER OF WAVE SETS IS LESS THAN 20-- ', 
     +          ' RESETTING THE NUMBER OF WAVE SETS TO BE 20'///)
        NSETS = 20
      END IF
C
C4------ALLOCATE SPACE FOR UNSATURATED FLOW.
      ALLOCATE (IUZFBND(MXNDUZF))
      IUZFBND = 0
      MAXCELL = NODLAY(1)
      DO I = 2, NLAY
        II = NODLAY(I)
        IF ( II.GT.MAXCELL ) MAXCELL = II
      END DO
C
C10-----READ IN BOUNDARY ARRAY FOR UNSATURATED FLOW. 
C       IUZFBND IS USG NUMBER FOR UNSTRUCTURED, AND 
C       IT IS LAYER NUMBER FOR STRUCTURED AS READ. 
      IF(IUNSTR.EQ.0)THEN
        CALL U2DINT(ITEMP, aname(1), NROW, NCOL, 0, In, IOUT)
        N=0
        DO IR=1,NROW
          DO IC=1,NCOL
            N=N+1
            IF(ITEMP(IC,IR).LT.1 .OR. ITEMP(IC,IR).GT.NLAY) THEN
              WRITE(IOUT,56) IC,IR,ITEMP(IC,IR)
              CALL USTOP(' ')
            END IF
            IUZFBND(N) = ITEMP(IC,IR)
            !USGCELL(N) = (ITEMP(IC,IR)-1)*NROW*NCOL + (IR-1)*NCOL + IC
          ENDDO
        ENDDO
      ELSE
        CALL U2DINT(IUZFBND,ANAME(1),1,MXNDUZF,0,IN,IOUT)
        DO N = 1, MXNDUZF
          IF( IUZFBND(N).LT.1 .OR. IUZFBND(N).GT.MAXCELL ) THEN
            WRITE(IOUT,58) N,IUZFBND(N),MXNDUZF
            CALL USTOP(' ')
          END IF
          !USGCELL(N) = IUZFBND(N)
        END DO
      END IF
   56 FORMAT(/,' INVALID LAYER NUMBER IN IUZFBND FOR COLUMN: ',
     1       I0,'  ROW: ',I0,'  : ',I0)
   58 FORMAT(/,' VALUE IN IUZFBND AT CELL LOCATION: ',I0,
     1       'IS SPECIFIED AS: ',I0,' AND IS LARGER THAN MAX CELLS: I0')

!     ALLOCATE ONLY CELLS THAT HAVE A NON-ZERO VALUE FOR IUZFBND
!     LAYNUMS IS THE MF CELL NUMBER FOR EACH LAYER FOR EACH UZF CELL
      NUMACTIVE = 0
      DO N = 1, MXNDUZF
        NN = IUZFBND(N)
        LAYNUMS(N,1) = NN
        IF ( NN.GT.0 ) THEN
            NUMACTIVE = NUMACTIVE + 1
            NN = IUZFBND(N)
            LAYNUMS(N,1) = NN
            DO I = 2, NLAY
              CALL FIRST_ACTIVE_BELOW3(NN) 
              LAYNUMS(N,I) = NN
            END DO 
        END IF
      END DO
      IF ( IUZFOPT.EQ.1 .OR. IUZFOPT.EQ.2 ) THEN
        IUZM = NUMACTIVE
        NWAV = NTRAIL*(NSETS+1)
        NUZCL = NCOL
        NUZRW = NROW
C
C5------SET DIMENSIONS FOR UNSATURATED ZONE ARRAYS TO 1 IF NO
C      UNSATURATED ZONE
      ELSE
        IUZM = 1
        NWAV = 1
        NUZCL = 1
        NUZRW = 1
      END IF
      MXNDUZF_ACT = NUZCL * NUZRW
      ALLOCATE (CHECKTIME(NWAV), MORE(NWAV))
C6------CALCULATE SPACE USED FOR LISTING UNSATURATED MOISTURE PROFILES.
      IF ( NUZGAG.GT.0 ) THEN
        NUZGAGAR = NUZGAG
      ELSE
        NUZGAGAR = 1
      END IF
C
C7------ALLOCATE SPACE FOR ARRAYS AND INITIALIZE.
      ALLOCATE (VKS(MXNDUZF))
      VKS = 0.0 
      IF ( Ireadsurfk > 0 ) THEN
          ALLOCATE (SURFK(MXNDUZF))
          SURFK = 0.0
      END IF
      ALLOCATE (EPS(MXNDUZF_ACT), THTS(MXNDUZF_ACT), THTI(MXNDUZF_ACT))
      EPS = 0.0
      THTS = 0.0
      THTI = 0.0
      TOTRUNOFF = 0.0D0
      ALLOCATE (THTR(MXNDUZF_ACT))
      THTR = 0.0
      ALLOCATE (FINF(MXNDUZF),PETRATE(MXNDUZF),UZFETOUT(MXNDUZF))
      IF ( Isavefinf > 0 ) THEN
        ALLOCATE(FINFSAVE(MXNDUZF))
      ELSE
        ALLOCATE(FINFSAVE(1))
      END IF
      FINFSAVE = 0.0
      ALLOCATE (GWET(MXNDUZF))
      IF ( IETFLG.NE.0 ) THEN
        ALLOCATE (CUMGWET(MXNDUZF))
      ELSE
        ALLOCATE (CUMGWET(1))
      END IF
      FINF = 0.0
      PETRATE = 0.0
      UZFETOUT = 0.0
      GWET = 0.0
      CUMGWET = 0.0
      FNETEXFIL1 = 0.0
      FNETEXFIL2 = 0.0
      TIMEPRINT = 0.0
      ALLOCATE (FBINS(52))
      FBINS = 0.0
      ALLOCATE (ROOTDPTH(MXNDUZF))
      ROOTDPTH = 0.0
      ALLOCATE (WCWILT(MXNDUZF_ACT))
      WCWILT = 0.0
      ALLOCATE (SEEPOUT(MXNDUZF), EXCESPP(MXNDUZF))
      IF ( ETOFH_FLAG.GT.0 ) THEN
        ALLOCATE (AIR_ENTRY(MXNDUZF), H_ROOT(MXNDUZF))
        ALLOCATE (ROOTACT(MXNDUZF))
      ELSE
        ALLOCATE (AIR_ENTRY(1), H_ROOT(1))
        ALLOCATE (ROOTACT(1))
      END IF
      ALLOCATE (REJ_INF(MXNDUZF))
      SEEPOUT = 0.0
      EXCESPP = 0.0
      REJ_INF = 0.0
      AIR_ENTRY = 0.0
      H_ROOT = 0.0
      ROOTACT = 1.0
!      AIR_ENTRY = -16.0
!      H_ROOT = -15000.0
      ALLOCATE (IUZLIST(4, NUZGAGAR))
      IUZLIST = 0
      ALLOCATE (NWAVST(MXNDUZF_ACT))
      NWAVST = 1
      ALLOCATE (CUMUZVOL(5))
      CUMUZVOL = 0.0D0
      ALLOCATE (UZTSRAT(8))
      UZTSRAT = 0.0D0
      ALLOCATE (UZTOTBAL(MXNDUZF_ACT,7))
      UZTOTBAL = 0.0D0
crgn changed allocation 10/23/06
      ALLOCATE (UZFLWT(MXNDUZF))
      UZFLWT = 0.0D0
      ALLOCATE (UZSTOR(MXNDUZF_ACT))
      UZSTOR = 0.0D0
      ALLOCATE (DELSTOR(MXNDUZF_ACT))
      DELSTOR = 0.0D0
cdep changed allocation of UZOLSFLX 7/30/08
      ALLOCATE (UZOLSFLX(MXNDUZF))
      UZOLSFLX = 0.0D0
      ALLOCATE (HLDUZF(MXNDUZF))
      ALLOCATE (LANDLAYER(MXNDUZF))
      LANDLAYER = 1
      HLDUZF = 0.0D0
      ALLOCATE (IUZHOLD(2, MXNDUZF))
      nrnc = 1
      DO irhld = 1, NROW
        DO ichld = 1, NCOL
          IUZHOLD(1, nrnc) = irhld
          IUZHOLD(2, nrnc) = ichld
          nrnc = nrnc + 1
        END DO
      END DO
      ALLOCATE (ITRLSTH(NWAV))
      ITRLSTH = 0
      ALLOCATE (UZDPIT(NWAV))
      UZDPIT = 0.0D0
      ALLOCATE (UZDPST(NWAV,IUZM))
      UZDPST = 0.0D0
      ALLOCATE (UZTHIT(NWAV))
      UZTHIT = 0.0D0
      ALLOCATE (UZTHST(NWAV,IUZM))
      UZTHST = 0.0D0
      ALLOCATE (UZSPIT(NWAV))
      UZSPIT = 0.0D0
      ALLOCATE (UZSPST(NWAV,IUZM))
      UZSPST = 0.0D0
      ALLOCATE (UZFLIT(NWAV))
      UZFLIT = 0.0D0
      ALLOCATE (UZFLST(NWAV,IUZM))
      UZFLST = 0.0
      ALLOCATE (LTRLIT(NWAV))
      LTRLIT = 0
      ALLOCATE (LTRLST(NWAV,IUZM))
      LTRLST = 0
      ALLOCATE (ITRLIT(NWAV))
      ITRLIT = 0
      ALLOCATE (ITRLST(NWAV,IUZM))
      ITRLST = 0
      IF ( RTSOLUTE.GT.0 ) THEN
        ALLOCATE (RTSOLWC(NLAY,MXNDUZF))
        RTSOLWC = 0.0
        ALLOCATE (RTSOLFL(NLAY,MXNDUZF))
        RTSOLFL = 0.0
        ALLOCATE (RTSOLDS(NLAY,MXNDUZF))
        RTSOLDS = 0.0
      ELSE
        ALLOCATE (RTSOLWC(1,1))
        RTSOLWC = 0.0
        ALLOCATE (RTSOLFL(1,1))
        RTSOLFL = 0.0
        ALLOCATE (RTSOLDS(1,1))
        RTSOLDS = 0.0
      END IF
      IF ( iunstr.EQ.0 ) THEN
          ALLOCATE (TEMP(NCOL,NROW))
          ALLOCATE (ITEMP(NCOL,NROW))
          TEMP = 0.0
          ITEMP = 0
      END IF
      
C
C8------PRINT OPTION CODE WHEN NUZTOP IS WITHIN SPECIFIED RANGE.
      IF ( IUZFOPT.LE.0 ) THEN
        iuzflg = 0
      ELSE
        iuzflg = 1
      END IF
C
C8b-----Set flag for determining if FINF will be provided by PRMS.
C       A value of zero means that FINF will not be set by PRMS.
      IGSFLOW = 0
      
      IF ( NUZTOP.GE.1 .AND. NUZTOP.LE.5 ) THEN
        IF ( NUZTOP.EQ.1 ) WRITE (IOUT, 9009)
 9009   FORMAT (' OPTION 1 -- RECHARGE IN UZF TO TOP LAYER ONLY ')
        IF ( NUZTOP.EQ.2 ) WRITE (IOUT, 9010)
 9010   FORMAT (' OPTION 2 -- RECHARGE IN UZF TO SPECIFIED NODE ', 
     +          'IN EACH VERTICAL COLUMN')
        IF ( NUZTOP.EQ.3 ) WRITE (IOUT, 9011)
 9011   FORMAT (' OPTION 3 -- RECHARGE IN UZF TO HIGHEST ACTIVE ', 
     +          'NODE IN EACH VERTICAL COLUMN')
       IF ( NUZTOP.EQ.4 ) WRITE (IOUT, 9008)
 9008  FORMAT (' OPTION 4 -- RECHARGE IN UZF TO HIGHEST CELL ', 
     +          'WITH WATER TABLE')
       IF ( NUZTOP.EQ.5 ) WRITE (IOUT, 9099)
 9099   FORMAT (' OPTION 5 -- RECHARGE IN UZF TO SPECIFIED CELL ', 
     +          'AND MODEL TOP IS HIGHEST ACTIVE CELL')
C
C9------STOP SIMULATION IF NUZTOP IS NOT WITHIN SPECIFIED RANGE.
      ELSE
        WRITE (IOUT, 9012) NUZTOP
 9012   FORMAT (1X, 'ILLEGAL RECHARGE OPTION CODE IN UZF (NUZTOP = ', 
     +          I5, ') -- SIMULATION ABORTING')
        CALL USTOP(' ')
      END IF
C13B-----DETERMINE LAYER NUMBER THAT RECEIVES RECHARGE FOR NUZTOP OPTION.
C        SET LAYER NUMBER FOR RECHARGE CELL TO LAYNUM FOR LATER USE.
      DO N = 1, MXNDUZF
        NN = IUZFBND(N)
        IF ( NUZTOP.EQ.1 .OR. NUZTOP.EQ.2 ) THEN
          IF ( IBOUND(NN).LT.1 ) THEN
            IUZFBND(N) = 0
          ELSE
            IF ( NUZTOP.EQ.1 ) THEN
              IUZFBND(N) = LAYNUMS(N,1)
            END IF
          END IF
          LAYNUM(N) = LAYNOD(NN)
          USGCELL(N) = NN
        ELSE IF ( NUZTOP.EQ.3 .OR. NUZTOP.EQ.5 ) THEN
          CALL FIRST_ACTIVE_BELOW3(NN)
          LAYNUM(N) = LAYNOD(NN)
          USGCELL(N) = NN
          IF ( IBOUND(NN).LT.1 ) THEN
            IUZFBND(N) = 0
          END IF
        ELSE IF ( NUZTOP.EQ.4 ) THEN
          CALL SETLAY(1)  
        END IF
      END DO
C
C11-----READ STREAM AND LAKE ARRAY FOR ROUTING OVERLAND FLOW.
      IF ( IRUNFLG.GT.0 ) THEN
        ALLOCATE(IRUNBND(MXNDUZF)) 
        IRUNBND = 0
        IF(IUNSTR.EQ.0)THEN
          CALL U2DINT(ITEMP, aname(2), NROW, NCOL, 0, In, IOUT)
          CALL col_row2node_int(NCOL, NROW, IRUNBND, ITEMP)
        ELSE
          CALL U2DINT(IRUNBND, aname(2),1,MXNDUZF,0,IN,IOUT)
        END IF
      ELSE
        ALLOCATE(IRUNBND(1)) 
        IRUNBND = 0
      END IF
C
C5B------READ AND SET VALUES FOR SOLUTE ROUTING IN UNSATURATED ZONE
C
      IF ( RTSOLUTE.GT.0 ) THEN
        WRITE(IOUT, 8051)                       !EDM
 8051   FORMAT(' LMT ACTIVE: WILL WRITE UZF FLUXES TO FILE SPECIFIED ',
     +         'IN LMT INPUT FILE')             !EDM
        ALLOCATE(GRIDSTOR(MXNDUZF*NLAY))   
        ALLOCATE(GRIDET(MXNDUZF*NLAY))
      ELSE
        ALLOCATE(GRIDSTOR(1),GRIDET(1))
      END IF
      GRIDSTOR = 0.0D0  
      GRIDET = 0.0D0
C
C12-----READ VERTICAL HYDRAULIC CONDUCTIVITY FROM UZF INPUT FILE.
      IF ( abs(IUZFOPT).EQ.1 ) THEN    !RGN 2/6/17
        IF ( iunstr.EQ.0 ) THEN
          CALL U2DREL(TEMP(:,:), aname(6), NUZRW, NUZCL, 0, In, IOUT)
          CALL col_row2node(NUZCL, NUZRW, VKS, TEMP)
        ELSE
C Read VKS for unstructured grid
          CALL U2DREL_1D(VKS,ANAME(6),1,MXNDUZF,0,IN,IOUT)
        END IF
C
C13-----CHECK FOR ERRORS IN VERTICAL HYDRAULIC CONDUCTIVITY
        DO n = 1, MXNDUZF
          iflgbnd = 1
          IF ( IUZFBND(n).NE.0 ) THEN
            IF ( VKS(n).LT.CLOSEZERO ) THEN
              WRITE (IOUT, 9013) n
              iflgbnd = 0
            END IF
          END IF
          IF ( iflgbnd.EQ.0 ) IUZFBND(n) = 0
        END DO
 9013   FORMAT (1X/, ' SATURATED VERTICAL K FOR CELL ',I0
     +          ' IS LESS THAN OR EQUAL TO ZERO',/
     +          ' SETTING UNSATURATED FLOW IN CELL TO INACTIVE')
      END IF
C
C12b-----READ SURFACE CONDUCTIVITY FROM UZF INPUT FILE.
      IF ( Ireadsurfk > 0 ) THEN
        IF ( iunstr.EQ.0 ) THEN
          CALL U2DREL(TEMP(:,:), aname(9), NROW, NCOL, 0, In, IOUT)
          CALL col_row2node(NCOL, NROW, SURFK, TEMP)
        ELSE
          CALL U2DREL_1D(SURFK,ANAME(9),1,MXNDUZF,0,IN,IOUT)
        END IF
C
C13b-----CHECK FOR ERRORS IN SURFACE K
        DO n = 1, MXNDUZF
          iflgbnd = 1
          IF ( IUZFBND(n).NE.0 ) THEN
            IF ( SURFK(n).LT.CLOSEZERO ) THEN
              WRITE (IOUT, 9030) n
 9030         FORMAT (1X/, 'LAND SURFACE K FOR CELL ', 
     +                I0, ' IS LESS THAN OR EQUAL TO ',
     +               'ZERO-- SETTING LAND SURFACE K EQUAL TO ', 
     +               'UNSAT. K')
              iflgbnd = 0
            END IF
          END IF
          IF ( iflgbnd.EQ.0 ) THEN
            SURFK(n) = VKS(n)
          END IF
        END DO
      END IF
!
      IF ( iuzflg.GT.0 ) THEN
C
C14-----READ BROOKS-COREY EPSILON ASSUMING IT IS CONSTANT THROUGHOUT
C        VERTICAL COLUMN.
        if (iunstr.eq.0)then
          CALL U2DREL(TEMP(:,:), aname(5), NUZRW, NUZCL, 0, In, IOUT)
          CALL col_row2node(NUZCL, NUZRW, EPS, TEMP)
        else
          CALL U2DREL_1D(EPS,ANAME(5),1,MXNDUZF,0,IN,IOUT)
        end if
C
C15-----READ SATURATED WATER CONTENT FOR UNSATURATED ZONE ASSUMING IT
C       IS CONSTANT THROUGHOUT VERTICAL COLUMN.
        if (iunstr.eq.0)then
          CALL U2DREL(TEMP(:,:), aname(3), NUZRW, NUZCL, 0, In, IOUT)
          CALL col_row2node(NUZCL, NUZRW, THTS, TEMP)
        else
          CALL U2DREL_1D(THTS,ANAME(3),1,MXNDUZF,0,IN,IOUT)
        end if
C
        IF ( ITHTRFLG.GT.0 )THEN
          if (iunstr.eq.0)then
            CALL U2DREL(TEMP(:,:), aname(4), NUZRW, NUZCL, 0, In, IOUT)
            CALL col_row2node(NUZCL, NUZRW, THTR, TEMP)
          else
            CALL U2DREL_1D(THTR,ANAME(4),1,MXNDUZF,0,IN,IOUT)
          end if
      END IF
C
C15-----READ AIR ENTRY PRESSURE FOR UNSATURATED ZONE ASSUMING IT
C       IS CONSTANT THROUGHOUT VERTICAL COLUMN.
!        CALL U2DREL_1D(AIR_ENTRY, aname(3), NUZRW, NUZCL, 0, In, IOUT)
C
C
C15-----READ AIR ENTRY PRESSURE FOR UNSATURATED ZONE ASSUMING IT
C       IS CONSTANT THROUGHOUT VERTICAL COLUMN.
!        CALL U2DREL_1D(H_ROOT, aname(3), NUZRW, NUZCL, 0, In, IOUT)
C
C16-----READ INITIAL WATER CONTENT FOR UNSATURATED ZONE ASSUMING IT
C         IS CONSTANT THROUGHOUT VERTICAL COLUMN. DO NOT READ
C         INITIAL WATER CONTENT IF PERIOD IS STEADY STATE.
        IF ( ISSFLG(1).EQ.0 .OR. ITHTIFLG.GT.0 ) THEN 
          if (iunstr.eq.0)then
            CALL U2DREL(TEMP(:,:), aname(8), NUZRW, NUZCL, 0, In, IOUT)
            CALL col_row2node(NUZCL, NUZRW, THTI, TEMP)
          else
            CALL U2DREL_1D(THTI,ANAME(8),1,MXNDUZF,0,IN,IOUT)
          end if
        END IF
C
C17-----CHECK FOR ERRORS IN EPS, THTS, AND THTI ARRAYS.
        DO N = 1, MXNDUZF
          iflgbnd = 1
          IF ( IUZFBND(N).GT.0 ) THEN            
            IF ( THTS(N).LT.CLOSEZERO ) THEN
              WRITE (IOUT, 9014) N, THTS(N)
              iflgbnd = 0
            END IF
            IF ( ISSFLG(1).EQ.0 ) THEN
              IF ( THTI(N).LT.CLOSEZERO ) THEN
                WRITE (IOUT, 9015) N, THTI(N)
                iflgbnd = 0
              END IF
            END IF
            IF ( EPS(N).LT.CLOSEZERO ) THEN
              WRITE (IOUT, 9016) N, EPS(N)
              iflgbnd = 0
            END IF
!              IF ( AIR_ENTRY(N).GT.-CLOSEZERO ) THEN
!                WRITE (IOUT, 9029) N, AIR_ENTRY(ncck, nrck)
!                iflgbnd = 0
!              END IF
!              IF ( H_ROOT(N).GT.-CLOSEZERO ) THEN
!                WRITE (IOUT, 9030) N, H_ROOT(ncck, nrck)
!                iflgbnd = 0
!              END IF
          END IF
          IF ( iflgbnd.EQ.0 ) IUZFBND(N) = 0
        END DO
C
C18-----COMPUTE RESIDUAL WATER CONTENT (THTR) FOR ALL UNSATURATED CELLS
C       AS THE DIFFERENCE BETWEEN SATURATED WATER CONTENT AND SPECIFIC
C       YIELD OF UPPERMOST ACTIVE LAYER.
C need to figure out what uppermost layer means in the context of unstructured grids.
C layer number for each cell is stored in NODLAY
        IF ( IUZFOPT.GT.0 .AND. ITRSS.NE.0 .AND. ITHTRFLG.EQ.0 ) THEN
          nrth = 1
          ncth = 0
          DO N = 1, MXNDUZF
            ncth = ncth + 1
            isyflg = 1
            iuzflg = IUZFBND(N)
            NN = USGCELL(N)
            ibndflg = IBOUND(NN)
            nlth = NODLAY(NN)  
            IF ( iuzflg.GT.0 ) THEN
              DO WHILE ( ibndflg.EQ.0 )
                CALL FIRST_ACTIVE_BELOW3(NN)
                nlth = NODLAY(NN)
                ibndflg = IBOUND(NN)
              END DO
C
C19-----SPECIFIC YIELD IS STORAGE CAPACITY DIVIDED BY AREA OF MODEL CELL.
              AREA_SNGL = SNGL( AREA(NN) )
              IF ( ibndflg.GT.0 ) THEN                        
                sy = 0.0
                IF ( Iunitlpf.GT.0 ) THEN
                  IF ( LAYHDT(nlth).GT.0 ) THEN
C use LPF SC2, Iunitlpf>0
                    sy = SC2(NN)/AREA_SNGL
                  ELSE
                    WRITE (IOUT, 9017) LAYHDT(nlth), NN
                   CALL USTOP(' ')
                  END IF
!                ELSE IF ( Iunitupw.GT.0 ) THEN
!                  IF ( LAYHDT(nlth).EQ.0 ) THEN
!                    THICK = TOP(NN)- BOT(NN)
!                    sy = SC2UPW(ncth, nrth, nlth)/SNGL((THICK*AREA(NN)))
!                  ELSE
!                    sy = SC2UPW(ncth, nrth, nlth)/AREA_SNGL
!                  END IF 
                ELSE IF ( Iunitbcf.GT.0 ) THEN                
                  IF ( LAYCON(nlth).LT.2 ) THEN
                    sy = SC1(NN)/AREA_SNGL
                  ELSEIF(LAYCON(nlth).EQ.3 .OR. LAYCON(nlth).EQ.2) THEN
                    sy = SC2(NN)/AREA_SNGL
                  ELSE
                    kkrch = 0
                    DO k = 1, nlth
                      IF(LAYCON(K).EQ.3 .OR. LAYCON(K).EQ.2)
     +                 kkrch = kkrch + 1
                    END DO
                    node = (kkrch-1)*NROW*NCOL + (nrth-1)*NCOL + ncth
                    sy = SC2(node)/AREA_SNGL
!                    sy = 0.0
!                    isyflg = 0
                  END IF
                END IF
                IF ( sy.GT.0.0 ) THEN
                  isyflg = 1
                  THTR(N) = THTS(N) - sy
                ELSE
                  isyflg = 0
                  THTR(N) = 0.0D0
                  WRITE (IOUT, 9018) NN
                  IUZFBND(N) = 0
                END IF
                if (ncth==NCOL ) then
                  ncth = 0
                  nrth = nrth + 1
                endif
              ELSE IF ( ibndflg.EQ.0 ) THEN
                isyflg = 0
              END IF
              test = (THTI(N)-THTR(N))
              IF ( test.LT.CLOSEZERO ) THTI(N) = THTR(N)
              test = THTS(N)-THTR(N)
              IF ( test.LT.CLOSEZERO ) THEN
                WRITE (IOUT, 9028) NN
                IUZFBND(N) = 0
              END IF
            ELSE
              THTR(N) = 0.0
            END IF
C
C20-----IF SPECIFIC YIELD IS 0 FOR UPPERMOST ACTIVE CELL AT COLUMN J
C       AND ROW I OR IF ALL LAYERS AT CELL ARE INACTIVE, SET
C       UNSATURATED FLOW AT CELL INACTIVE.
            IF ( isyflg.EQ.0 ) THEN
              WRITE (IOUT, 9018) NN
              IUZFBND(N) = 0
            END IF
          END DO
        END IF
      END IF
 9014 FORMAT (1X/,' SATURATED WATER CONTENT (THTS) FOR CELL ',
     +        I0, ' IS LESS THAN OR EQUAL TO ZERO: ',F12.3,/,
     +        ' SETTING UNSATURATED FLOW IN CELL TO INACTIVE')
 9015 FORMAT (1X/, ' INITIAL WATER CONTENT (THTI) FOR CELL ', 
     +        I0,' IS LESS THAN OR EQUAL TO ZERO: ',F12.3,/,
     +        ' SETTING UNSATURATED FLOW IN CELL TO INACTIVE')
 9016 FORMAT (1X/, 'BROOKS-COREY EPSILON (EPS) FOR CELL ',I0, 
     +        ' IS LESS THAN OR EQUAL TO ZERO: ',F12.3,/,
     +        ' SETTING UNSATURATED FLOW IN CELL TO INACTIVE')
! 9029 FORMAT (1X/, 'AIR ENTERY PRESSURE (AIR_ENTRY) FOR CELL ', I0,
!     +        ' IS GREATER THAN OR EQUAL TO ZERO: ',F12.3,/,
!     +        ' SETTING UNSATURATED FLOW IN CELL TO INACTIVE')
! 9030 FORMAT (1X/, 'AIR ENTERY PRESSURE (H_ROOT) FOR CELL ', I0,
!     +        ' IS GREATER THAN OR EQUAL TO ZERO: ',F12.3,/,
!     +        ' SETTING UNSATURATED FLOW IN CELL TO INACTIVE')
 9017 FORMAT(1X/,' PROGRAM TERMINATED-LAYHDT IN LPF PACKAGE MUST'
     +       ' BE GREATER THAN ZERO, LAYHDT: ',I0,
     +       ' FOR UPPERMOST ACTIVE CELL',/,
     +       ' SO SPECIFIC YIELD CAN BE USED FOR COMPUTING',
     +       ' RESIDUAL WATER CONTENT-- CELL NUMBER: ',I0)
 9028 FORMAT (1X/, ' SATURATED WATER CONTENT FOR UPPERMOST ACTIVE ',
     +        'CELL IS LESS THAN OR EQUAL TO RESIDUAL WATER CONTENT',
     +        /,' SETTING UNSATURATED FLOW IN CELL TO INACTIVE--',
     +        ' CELL NUMBER: ',I0)
 9018 FORMAT (1X/,' SPECIFIC YIELD FOR UPPERMOST ACTIVE ', 
     +        'CELL IS LESS THAN OR EQUAL TO ZERO',/,
     +        ' SETTING UNSATURATED FLOW IN CELL TO INACTIVE--',
     +        ' CELL NUMBER: ',I0)
C
C21-----READ FILES FOR PRINTING TIME SERIES WATER CONTENT PROFILES.
      IF ( NUZGAG.GT.0 ) THEN
        IF ( IUNSTR.EQ.0 ) THEN
          CALL UZGAGE(IOUT, In)
        ELSE
          CALL UZGAGE_UNSTR(IOUT, In) 
        END IF
      END IF
C
C29-----PRINT WARINING WHEN UNITS ARE UNDEFINED IN MODFLOW.
      IF ( ITMUNI.EQ.0 .OR. LENUNI .EQ. 0 ) THEN
        WRITE(IOUT,*)'****Units are undefined. This may cause ',
     +  'unfortunate results when using GSFLOW****'
      END IF
C
      IF ( Iunitlpf.GT.0 .OR. Iunitupw.GT.0 ) THEN 
        IF ( ABS(IUZFOPT).NE.1 ) CALL SGWF2UZF7VKSu1(Iunitlpf,Iunitupw)
      END IF
      fkmax = 86400.0
      fkmin = 1.0E-4
      IF ( ITMUNI.EQ.1 ) THEN
        fkmax = fkmax/86400.0
        fkmin = fkmin/86400.0
      ELSE IF ( ITMUNI.EQ.2 ) THEN
        fkmax = fkmax/1440.0
        fkmin = fkmin/1440.0
      ELSE IF ( ITMUNI.EQ.3 ) THEN
        fkmax = fkmax/24.0  
        fkmin = fkmin/24.0
      ELSE IF ( ITMUNI.EQ.5 ) THEN
        fkmax = fkmax*365.0
        fkmin = fkmin*365.0
      END IF    
      IF ( LENUNI.EQ.1 ) THEN
        fkmax = fkmax/0.3048
        fkmin = fkmin/0.3048
      ELSE IF ( LENUNI.EQ.3 ) THEN
        fkmax = fkmax*100.0
        fkmin = fkmin*100.0
      END IF 
      range=LOG(fkmax)-LOG(fkmin)
      finc=range/50.0
      FBINS(1) = LOG(fkmin)
C
C30-----BIN INFILTRATION RATES.
      DO ivol = 2, 51
        FBINS(ivol) = FBINS(ivol-1)+ finc
        FBINS(ivol-1) = EXP(FBINS(ivol-1))
      END DO
      FBINS(51) = EXP(FBINS(51))
C
C31-----SAVE POINTERS FOR GRID AND RETURN.
      RETURN
      END SUBROUTINE GWF2UZF7ARu1
C
C-------SUBROUTINE PARSEUZFOPTIONS
      SUBROUTINE PARSEUZFOPTIONS(In,LINE,text)
C     ******************************************************************
C     PARSE KEYWORD OPTIONS
C     ******************************************************************
      USE GWFUZFMODULE
      USE GLOBAL,       ONLY: IOUT
      IMPLICIT NONE
C     ------------------------------------------------------------------
C     SPECIFICATIONS:
C     ------------------------------------------------------------------
C     ARGUMENTS
C     ------------------------------------------------------------------
      INTEGER, INTENT(IN) :: In
      CHARACTER(LEN=200), INTENT(INOUT) :: line
      character(len=16), INTENT(IN)  :: text
C     ------------------------------------------------------------------
C     LOCAL VARIABLES
C     ------------------------------------------------------------------
!      DOUBLE PRECISION test
      INTEGER istart, istop, lloc, iheader, i
      REAL r, SMOOTH
      INTEGER intchk, Iostat
      logical :: found
C     ------------------------------------------------------------------
      IHEADER = 0
      LLOC=1
      found = .false.
      CALL URWORD(LINE,LLOC,ISTART,ISTOP,1,I,R,IOUT,IN)
        ! determine the type of header (-1=error, 0=noheader, 1=old style, 2=new style)
      select case(line(istart:istop))
      case('OPTIONS')
        write(iout,'(/1x,a)') 'PROCESSING '//
     +            trim(adjustl(text)) //' OPTIONS'
        write(iout,*)
        iheader = 2
      case('SPECIFYTHTR','SPECIFYTHTI','NOSURFLEAK')
        iheader = 1
      case default
        read(line(istart:istop),*,IOSTAT=Iostat) intchk
        if( Iostat == 0 ) then
          iheader = 0
        else
          iheader = -1
        endif
      end select
      IF ( IHEADER == 2 ) THEN
        CALL URDCOM(In, IOUT, line)
        DO
        LLOC=1
        CALL URWORD(LINE,LLOC,ISTART,ISTOP,1,I,R,IOUT,IN)
        select case (LINE(ISTART:ISTOP))
          case('SPECIFYTHTI')
            ITHTIFLG = 1
            WRITE(iout,*)
            WRITE(IOUT,'(A)')' INITIAL WATER CONTENT (THTI) WILL BE ',
     +                 'READ FOR THE FIRST SS OR TR STRESS PERIOD'
            WRITE(iout,*)
         case('SPECIFYTHTR')
          ITHTRFLG = 1
          WRITE(iout,*)
          WRITE(IOUT,'(A)')' RESIDUAL WATER CONTENT (THTR) WILL BE ',
     +                'READ AND USED FOR THE FIRST TRANSIENT STRESS ',
     +                'PERIOD'
          WRITE(iout,*)
          case('ETSQUARE')
            i=1
            CALL URWORD(line, lloc, istart, istop, 3, i, smooth, 
     +                  IOUT, In)
            SMOOTHET = smooth
            IF( SMOOTHET<1.0E-7 ) SMOOTHET = 1.0D-7
            IF( SMOOTHET>1.0 ) SMOOTHET = 1.0D0
            ETOPT = 2
            WRITE(iout,*)
            WRITE(IOUT,'(A)')
     +            ' A SQUARE ET FUNCTION WILL BE USED TO SIMULATE GW ET'
            WRITE(iout,*)
          case('CAPILLARYUZET')
            ETOFH_FLAG = 1
            WRITE(iout,*)
            WRITE(IOUT,'(A)')
     +            'AIR ENTRY PRESSURE AND ROOT PRESSURE WILL BE ',
     +            'SPECIFIED BY USER AND UZ ET WILL BE SIMULATED ',
     +            'AS PRESSURE-HEAD DEPENDENT'
            WRITE(iout,*)
          case('NOSURFLEAK')
            Iseepsupress = 1
            WRITE(iout,*)
            WRITE(IOUT,'(A)')' SURFACE LEAKAGE WILL NOT BE SIMULATED '
            WRITE(iout,*)
          case('SPECIFYSURFK')
            Ireadsurfk = 1
            WRITE(iout,*)
            WRITE(IOUT,'(A)')'HYDRAULIC CONDUCTIVITY OF LAND SURFACE ',
     +                       'WILL BE READ'
            WRITE(iout,*)
            found = .true.
          case('REJECTSURFK')
              Isurfkreject = 1
              WRITE(iout,*)
              WRITE(IOUT,'(A)')'INFILTRATION WILL BE REJECTED USING '
     +                    ,'LAND SURFACE K'
              WRITE(iout,*)
          case('SEEPSURFK')
              Iseepreject = 1
              WRITE(iout,*)
              WRITE(IOUT,'(A)')'SURFACE LEAKAGE WILL BE CALCULATED ',
     +                         'USING LAND SURFACE K'
              WRITE(iout,*)
              found = .true.
          case('SAVEFINF')
              Isavefinf = 1
              WRITE(iout,*)
              WRITE(IOUT,'(A)')'VALUES SPECIFIED IN FINF FOR ',
     +                         'TRANSIENT GSFLOW MODELS WILL BE SAVED'
              WRITE(iout,*)
          case ('NETFLUX')
            CALL URWORD(LINE,LLOC,ISTART,ISTOP,2,UNITRECH,R,IOUT,IN)
            IF(UNITRECH.LT.0) UNITRECH=0
            CALL URWORD(LINE,LLOC,ISTART,ISTOP,2,UNITDIS,R,IOUT,IN)
            IF(UNITDIS.LT.0) UNITDIS=0
            IF ( UNITRECH > 0 .AND. UNITDIS > 0 ) INETFLUX = 1
            IF ( INETFLUX > 0 ) WRITE(IOUT,31) UNITRECH,UNITDIS
   31 FORMAT(1X,' OUTPUT WILL BE WRITTEN TO NETRECH AND NETDIS ',
     +                 'FILES WITH UNIT NUMBERS ',I10,I10, 
     +                 ', RESPECTIVELY')

          case ('END')
            write(iout,'(/1x,a)') 'END PROCESSING '//
     +            trim(adjustl(text)) //' OPTIONS'
            CALL URDCOM(In, IOUT, line)
            exit
          case default
              !Likely misspelled or unsupported 
              ! so terminate here.
              WRITE(IOUT,*) 'Invalid '//trim(adjustl(text))
     +                   //' Option: '//LINE(ISTART:ISTOP)
              CALL USTOP('Invalid '//trim(adjustl(text))
     +                   //' Option: '//LINE(ISTART:ISTOP))
          end select
          CALL URDCOM(In, IOUT, line)
        ENDDO
      ELSE IF ( IHEADER == 1 ) THEN  
! SUPPORT OLD KEYWORD FORMAT  
        do
        if (istart == len(line)) exit
        select case (LINE(ISTART:ISTOP))
        case('SPECIFYTHTR')
          ITHTRFLG = 1
          WRITE(iout,*)
          WRITE(IOUT,'(A)')' RESIDUAL WATER CONTENT (THTR) WILL BE ',
     +                'READ AND USED FOR THE FIRST TRANSIENT STRESS ',
     +                'PERIOD'
          WRITE(iout,*)
          found = .true.
        case('SPECIFYTHTI')
          ITHTIFLG = 1
          WRITE(iout,*)
          WRITE(IOUT,'(A)')' INITIAL WATER CONTENT (THTI) WILL BE ',
     +                 'READ FOR THE FIRST SS OR TR STRESS PERIOD'
          WRITE(iout,*)
          found = .true.
        case('NOSURFLEAK')
          Iseepsupress = 1
          WRITE(iout,*)
          WRITE(IOUT,'(A)')' SURFACE LEAKAGE WILL NOT BE SIMULATED '
          WRITE(iout,*)
          found = .true.
        case('#')              !IN CASE A COMMENT IS ADDED TO THE END OF THE LINE. 10/19/2017
          WRITE(iout,*)
          WRITE(IOUT,'(A)')' COMMENT "#" ENCOUNTERED. EXITING OPTIONS'
          WRITE(iout,*)
          EXIT
        case default
          !Likely misspelled or unsupported 
          ! so terminate here.
          WRITE(IOUT,*) 'Invalid '//trim(adjustl(text))
     +                   //' Option: '//LINE(ISTART:ISTOP)
          CALL USTOP('Invalid '//trim(adjustl(text))
     +                   //' Option: '//LINE(ISTART:ISTOP))
        end select
        CALL URWORD(LINE,LLOC,ISTART,ISTOP,1,I,R,IOUT,IN)
        end do
        if ( found ) CALL URDCOM(In, IOUT, line)
      else
        if( Iostat .ne. 0 ) then
          WRITE(IOUT,*) 'Invalid '//trim(adjustl(text))
     +                    //' Option: '//LINE(ISTART:ISTOP)
          CALL USTOP('Invalid '//trim(adjustl(text))
     +                   //' Option: '//LINE(ISTART:ISTOP))
        end if
      END IF
      END SUBROUTINE
C
C------SUBROUTINE SGWF2UZF7VKSu1
      SUBROUTINE SGWF2UZF7VKSu1(Iunitlpf, Iunitupw) 
C     ******************************************************************
C     ASSIGN SATURATED VERTICAL HYDRAULIC CONDUCTIVITY ARRAY 
C     (VKS) IN UZF TO EQUAL VERTICAL HYDRAULIC CONDUCTIVITY IN LAYER-
C     PROPERTY FLOW PACKAGE
!--------REVISED FOR MODFLOW-2005 RELEASE 1.9, FEBRUARY 6, 2012
C     VERSION 1.0.5:  April 5, 2012
C     ******************************************************************
      USE GWFUZFMODULE, ONLY: VKS, IUZFBND, CLOSEZERO, NUZTOP, LAYNUM
      USE GLOBAL,       ONLY: NCOL, NROW, NLAY, IOUT, IBOUND, 
     +                        LAYHDT !, NODLAY
      USE GWFBCFMODULE, ONLY: LAYVKA, VKA, HK
!      USE GWFUPWMODULE, ONLY: LAYVKAUPW, VKAUPW, HKUPW
      IMPLICIT NONE
C    ------------------------------------------------------------------
C    SPECIFICATIONS:
C    ------------------------------------------------------------------
C     ARGUMENTS
C    ------------------------------------------------------------------
      INTEGER, INTENT(IN) :: Iunitlpf, Iunitupw
C    ------------------------------------------------------------------
C    LOCAL VARIABLES
C    ------------------------------------------------------------------
      INTEGER krck, ncck, nrck, iflgbnd, il, ill, nlayp1, node, nodeLAY
C    ******************************************************************
      nlayp1 = NLAY + 1
C
C1------CHECK TO SEE IF UPPERMOST ACTIVE CELL IS CONVERTABLE AND
C       SET VKS EQUAL TO VKALPF FOR CORRESPONDING MODEL CELL.
      krck = 1
      DO nrck = 1, NROW
        DO ncck = 1, NCOL
          node = (nrck-1)*NCOL + ncck
!   RGN 6/22/09. Add coded to find upper-most active layer
          il = 0
          IF ( NUZTOP.EQ.1 .OR. NUZTOP.EQ.2 ) THEN
            il = ABS(IUZFBND(node))
            IF ( il.GT.0 ) THEN
              nodeLAY = (il-1)*NROW*NCOL + (nrck-1)*NCOL + ncck
              IF ( IBOUND(nodeLAY).LT.1 ) il = 0
            END IF
          ELSE IF ( NUZTOP.EQ.3 ) THEN
            ill = 1
            il = 0
            DO WHILE ( ill.LT.nlayp1 )
              nodeLAY = (ill-1)*NROW*NCOL + (nrck-1)*NCOL + ncck
              IF ( IBOUND(nodeLAY).GT.0 ) THEN
                il = ill
                EXIT
              ELSE IF ( IBOUND(nodeLAY).LT.0 ) THEN
                EXIT
              END IF
CRGN made il = 0 when all layers for column are inactive 2/21/08
              ill = ill + 1
            END DO
          ELSE IF ( NUZTOP.EQ.4 ) THEN
            il = LAYNUM(node)
          ELSE IF ( NUZTOP.EQ.5 ) THEN
            il = ABS(IUZFBND(node))
            IF ( il.GT.0 ) THEN
              nodeLAY = (il-1)*NROW*NCOL + (nrck-1)*NCOL + ncck
              IF ( IBOUND(nodeLAY).LT.1 ) il = 0
            END IF 
          END IF
          krck = il
          IF ( krck.NE.0 ) THEN
            nodeLAY = (krck-1)*NROW*NCOL + (nrck-1)*NCOL + ncck
            IF ( IBOUND(nodeLAY).GT.0 ) THEN
              IF ( Iunitlpf.GT.0 ) THEN
                IF ( LAYHDT(krck).LT.1 ) THEN
                  WRITE (IOUT, *) 
     +                       'PROGRAM TERMINATED-LAYTYP MUST BE GREATER'
     +                       , ' THAN ZERO WHEN IUZFOPT IS 2'
                  CALL USTOP(' ')
                END IF
                IF ( LAYVKA(krck).EQ.0 ) THEN
                  VKS(node) = VKA(nodeLAY)
                ELSE
                  VKS(node) = HK(nodeLAY)/VKA(nodeLAY)
                END IF
!              ELSEIF ( Iunitupw.GT.0 ) THEN
!                IF ( LAYHDT(krck).GT.0 ) THEN
!                  nodeLAY = (il-1)*NROW*NCOL + (nrck-1)*NCOL + ncck
!                  IF ( LAYVKAUPW(krck).EQ.0 ) THEN
!                    VKS(node) = VKAUPW(ncck, nrck, krck)
!                  ELSE
!                    VKS(node) = HKUPW(ncck, nrck, krck)/
!     +                          VKAUPW(ncck, nrck, krck)
!                  END IF
!                ELSE
!                  WRITE (IOUT, *) 
!     +                       'PROGRAM TERMINATED-LAYTYP MUST BE GREATER'
!     +                       , ' THAN ZERO WHEN IUZFOPT IS 2'
!                  CALL USTOP(' ')
!                END IF
              END IF
              iflgbnd = 0
              IF ( IUZFBND(node).NE.0 ) THEN
                iflgbnd = 1
                IF ( VKS(node).LT.CLOSEZERO ) THEN
                  WRITE (IOUT, 9013) node
 9013             FORMAT (1X/, 'SATURATED VERTICAL K FOR CELL ', 
     +                    I0, ' IS LESS THAN OR EQUAL TO ',
     +                    'ZERO-- SETTING UNSATURATED FLOW IN CELL TO ',
     +                  'INACTIVE')
                  iflgbnd = 0
                END IF
              END IF
              IF ( iflgbnd.EQ.0 ) IUZFBND(node) = 0
            END IF
          END IF
        END DO
      END DO
C
C2------RETURN.
      RETURN
      END SUBROUTINE SGWF2UZF7VKSu1
C
C-------SUBROUTINE GWF2UZF7RPu1
      SUBROUTINE GWF2UZF7RPu1(In, Kkper, Kkstp, Iunitsfr)
C     ******************************************************************
C     READ AND CHECK VARIABLES EACH STRESS PERIOD 
!--------REVISED FOR MODFLOW-2005 RELEASE 1.9, FEBRUARY 6, 2012
C     VERSION 1.0.5:  April 5, 2012
C     ******************************************************************
      USE GWFUZFMODULE
      USE GLOBAL,       ONLY: NCOL, NROW, NLAY, IOUT, ISSFLG, IBOUND, 
     +                        HNEW, AREA, IUNSTR, TOP, BOT
      IMPLICIT NONE
C     -----------------------------------------------------------------
C     SPECIFICATIONS:
C     -----------------------------------------------------------------
C     ARGUMENTS
C     -----------------------------------------------------------------
      INTEGER In, Kkper, Kkstp, Iunitsfr
C     -----------------------------------------------------------------
C     LOCAL VARIABLES
C     -----------------------------------------------------------------
      REAL :: fks, thick, fcheck
      DOUBLE PRECISION h, VKS_DBLE, THTS_DBLE, THTI_DBLE
      DOUBLE PRECISION thtrcell
      DOUBLE PRECISION bottom, celtop, etdpth, surfinf
      DOUBLE PRECISION surfpotet, topeq
      INTEGER ic, iflginit, il, ilay, ill, ir, iss, jk, l, ncck,
     +        nrck, nuzf, land, nlayp1, node
      integer :: n, i, NN
      CHARACTER(LEN=24) aname(7)
      DATA aname(1)/' AREAL INFILTRATION RATE'/
      DATA aname(2)/'                 ET RATE'/
      DATA aname(3)/'     ET EXTINCTION DEPTH'/
      DATA aname(4)/'EXTINCTION WATER CONTENT'/
      DATA aname(5)/'      AIR ENTRY PRESSURE'/
      DATA aname(6)/'           ROOT PRESSURE'/
      DATA aname(7)/'           ROOT ACTIVITY'/
C     -----------------------------------------------------------------
      nlayp1 = NLAY + 1
C      
C2------READ INFILTRATION RATES FOR UZF CELLS AT THE BEGINNING OF EACH
C       STRESS PERIOD.
      iss = ISSFLG(Kkper)
      iflginit = 0
      excespp = 0.0 !rgn 9/11/2014
      READ (In, *) nuzf
      IF ( nuzf.LT.0 ) THEN
        WRITE (IOUT, *) 'USING INFILTRATION RATE FROM PREVIOUS STRESS '
        WRITE (IOUT, *) 'PERIOD.', 'CURRENT PERIOD IS: ', Kkper
      ELSE
C
C3------READ IN ARRAY FOR INFILTRATION RATE.
        IF (iunstr.eq.0) THEN
          CALL U2DREL(TEMP(:,:), aname(1), NROW, NCOL, 0, In, IOUT)
          CALL col_row2node(NCOL, NROW, FINF, TEMP)
        ELSE
          CALL U2DREL_1D(FINF,ANAME(4),1,MXNDUZF,0,IN,IOUT)
        END IF
C4------CHECK FOR NEGATIVE INFILTRATION RATES.
        DO N = 1, MXNDUZF
          IF ( IUZFBND(N).NE.0 ) THEN
            fks = VKS(N)
            IF ( Isurfkreject > 0 ) fks = SURFK(N)
            surfinf = FINF(N)
            IF ( FINF(N).LT.0.0 ) THEN
              WRITE (IOUT, 9002) N
 9002         FORMAT (1X/, 'INFILTRATION RATE FOR CELL ', I0, 
     +              ' IS LESS THAN ZERO-- SETTING RATE TO ZERO ')
              FINF(N) = 0.0
C
C5------SET INFILTRATION RATE TO SATURATED VERTICAL K WHEN RATE IS
C        GREATER THAN K AND ROUTE EXCESS WATER TO STREAM IF 
C        IRUNFLG IS NOT EQUAL TO ZERO.
     !!         ELSE IF ( FINF(N).GT.fks ) THEN               !rgn this moved to FM and BD as applied rate changes 5/8/17
     !!           EXCESPP(N) =  (FINF(N) - fks)*sngl(AREA(N))
     !!           FINF(N) = fks
            END IF
          END IF
          IF ( Isavefinf == 1 ) FINFSAVE(N)=FINF(N)
        END DO
      END IF
      IF ( IETFLG.NE.0 ) THEN
        READ (In, *) nuzf
        IF ( nuzf.LT.0 ) THEN
          WRITE (IOUT, 9004) Kkper
 9004     FORMAT (1X/, 'USING ET RATE FROM PREVIOUS STRESS ', 
     +            'PERIOD. CURRENT PERIOD IS: ', I0)
        ELSE
C
C6------READ IN ARRAY FOR ET RATE.
          IF (iunstr.eq.0) THEN
            CALL U2DREL(TEMP(:,:), aname(2), NROW, NCOL, 0, In, IOUT)
            CALL col_row2node(NCOL, NROW, PETRATE, TEMP)
          ELSE
            CALL U2DREL_1D(PETRATE,ANAME(4),1,MXNDUZF,0,IN,IOUT)
          END IF
C
C7-----CHECK FOR NEGATIVE ET RATES.
          DO N = 1, MXNDUZF
C8----ZERO ET ARRAY THAT IS PASSED TO PRMS.
            UZFETOUT(N) = 0.0
            IF ( IUZFBND(N).EQ.0 ) THEN
              surfpotet = PETRATE(N)
              IF ( surfpotet.GT.0.0 ) PETRATE(N) = 0.0
            ELSE IF ( PETRATE(N).LT.0.0 ) THEN
              WRITE (IOUT, 9005) N
 9005         FORMAT (1X/, 'POTENTIAL ET RATE FOR CELL ', I0, 
     +                ' IS LESS THAN ZERO ZERO-- SETTING RATE TO ZERO ')
              PETRATE(N) = 0.0
            END IF
          END DO
        END IF
        READ (In, *) nuzf
        IF ( nuzf.LT.0 ) THEN
          WRITE (IOUT, 9006) Kkper
 9006     FORMAT (/1x, 'USING ET EXTINCTION DEPTH FROM PREVIOUS ',
     +          'STRESS PERIOD. CURRENT PERIOD IS: ', I7)
        ELSE
C
C9------READ IN ARRAY FOR ET EXTINCTION DEPTH.
          IF (iunstr.eq.0) THEN
            CALL U2DREL(TEMP(:,:), aname(3), NROW, NCOL, 0, In, IOUT)
            CALL col_row2node(NCOL, NROW, ROOTDPTH, TEMP)
          ELSE
            CALL U2DREL_1D(ROOTDPTH,ANAME(3),1,MXNDUZF,0,IN,IOUT)
          END IF
        END IF
C
C10-----CHECK FOR NEGATIVE ET EXTINCTION DEPTH.
        DO N = 1, MXNDUZF
          NN = USGCELL(N)
          land = ABS(IUZFBND(N))
          IF ( land.EQ.0 ) THEN
            etdpth = ROOTDPTH(N)
            IF ( etdpth.GT.0.0 ) ROOTDPTH(N) = 0.0
          ELSEIF ( ROOTDPTH(N).LT.CLOSEZERO ) THEN
            WRITE (IOUT, 9007) N
 9007       FORMAT (1X/, 'ROOTING DEPTH FOR MODFLOW CELL ', I5, 
     +                    ' IS LESS THAN OR EQUAL TO ', 
     +                    'ZERO-- SETTING DEPTH TO ZERO ')
            ROOTDPTH(N) = 0.0
          END IF
!   RGN 6/22/09. Add coded to find upper-most active layer
          il = 0
          IF ( NUZTOP.EQ.1 .OR. NUZTOP.EQ.2 ) THEN
            il = IUZFBND(N)
            IF ( il.GT.0 ) THEN
              node = (il-1)*NROW*NCOL + (nrck-1)*NCOL + ncck
              IF ( IBOUND(node).LT.1 ) il = 0
            END IF
          ELSE IF ( NUZTOP.EQ.3 .OR. NUZTOP.EQ.5 ) THEN
            ill = 1
            il = 0
            DO WHILE ( ill.LT.nlayp1 )
              node = (ill-1)*NROW*NCOL + (nrck-1)*NCOL + ncck
              IF ( IBOUND(node).GT.0 ) THEN
                il = ill
                EXIT
              ELSE IF ( IBOUND(node).LT.0 ) THEN
                EXIT
              END IF
CRGN made il = 0 when all layers for column are inactive 2/21/08
              ill = ill + 1
            END DO
          ELSE IF ( NUZTOP.EQ.4 ) THEN
            il = LAYNUM(N)
          END IF
          land = ABS(IUZFBND(N))
          IF ( NUZTOP .EQ. 5 ) land = il
!
          IF ( il.GT.0 .AND. land.GT.0 ) THEN
            thick = sngl( TOP(land)- BOT(N) )
            IF ( ROOTDPTH(N).GT.0.9*thick ) THEN
              ROOTDPTH(N) = 0.9*thick
              WRITE (IOUT, 222) NN
            END IF
          END IF
        END DO
        END IF
  222 FORMAT('***WARNING*** ET EXTINCTION DEPTH IS BELOW LAYER BOTTOM',/
     +       'RESETTING DEPTH TO 90% OF CELL THICKNESS FOR CELL ',I0)
C
C11-----SKIP READING OF EXTINCTION WATER CONTENT ARRAY WHEN 
C         IUZFOPT IS ZERO.
        IF ( IUZFOPT.GT.0 ) THEN
          READ (In, *) nuzf
          IF ( nuzf.LT.0 ) THEN
            WRITE (IOUT, 9012) Kkper
 9012       FORMAT (/1X, 'USING EXTINCTION WATER CONTENT FROM PREVIOUS',
     +              ' STRESS PERIOD. CURRENT PERIOD IS: ', I7)
          ELSE
C
C12-----READ IN ARRAY FOR ET WATER CONTENT.
            IF (iunstr.eq.0) THEN
              CALL U2DREL(TEMP(:,:), aname(4), NROW, NCOL, 0, In, IOUT)
              CALL col_row2node(NCOL, NROW, WCWILT, TEMP)
            ELSE
              CALL U2DREL_1D(WCWILT,ANAME(4),1,MXNDUZF,0,IN,IOUT)
              CALL U2DREL(WCWILT,ANAME(4),1,MXNDUZF,0,IN,IOUT)  
            END IF
C
C13-----CHECK FOR EXTINCTION WATER CONTENT LESS THAN RESIDUAL WATER
C         CONTENT.
            DO N = 1, MXNDUZF
              IF ( IUZFBND(N).EQ.0 ) THEN
                IF ( IUZFBND(n).LT.1 .AND. WCWILT(n)
     +               .GT.0 ) WCWILT(n) = 0.0
                IF ( iss.NE.0 .AND. IUZFBND(n).GT.0 ) THEN
                  IF ( WCWILT(n).LT.THTR(n)+ZEROD9 )
     +                 THEN
                    WRITE (IOUT, 9014) n
 9014               FORMAT (1X/, 'EXTINCTION WATER CONTENT FOR ', 
     +                      'UZF CELL ', I0,
     +                      ' IS LESS THAN RESIDUAL WATER CONTENT', 
     +                      '-- SETTING EXTINCTION WATER ', 
     +                      'CONTENT EQUAL TO RESIDUAL WATER ', 
     +                      'CONTENT')
                    WCWILT(n) = THTR(n) + ZEROD9
                  END IF
                END IF
              ENDIF
            END DO
          END IF
C
C11-----READ AIR ENTRY PRESSURE HEAD IF CAPILLARYUZET IS SPECIFIED
C         IN OPTIONS BLOCK.
          IF ( ETOFH_FLAG == 1 ) THEN
            READ (In, *) nuzf
            IF ( nuzf.LT.0 ) THEN
              WRITE (IOUT, 9013) Kkper
 9013         FORMAT (/1X, 'USING AIR ENTRY PRESSURE FROM PREVIOUS',
     +              ' STRESS PERIOD. CURRENT PERIOD IS: ', I0)
            ELSE
C
C12-----READ IN ARRAY FOR AIR ENTRY PRESSURE.
              IF (iunstr.eq.0) THEN
                CALL U2DREL(TEMP(:,:),aname(5),NROW,NCOL,0,In,IOUT)
                CALL col_row2node(NCOL, NROW, AIR_ENTRY, TEMP)
              ELSE
              CALL U2DREL_1D(AIR_ENTRY,ANAME(5),1,MXNDUZF,0,IN,IOUT)
              END IF
            END IF
            READ (In, *) nuzf
            IF ( nuzf.LT.0 ) THEN
              WRITE (IOUT, 9015) Kkper
 9015         FORMAT (/1X, 'USING ROOT PRESSURE HEAD FROM PREVIOUS',
     +              ' STRESS PERIOD. CURRENT PERIOD IS: ', I0)
            ELSE            
C12-----READ IN ARRAY FOR ROOT PRESSURE HEAD.
              IF (iunstr.eq.0) THEN
                CALL U2DREL(TEMP(:,:),aname(6),NROW,NCOL,0,In,IOUT)
                CALL col_row2node(NCOL, NROW, H_ROOT, TEMP)
              ELSE
                CALL U2DREL_1D(H_ROOT,ANAME(6),1,MXNDUZF,0,IN,IOUT)
              END IF
            END IF
            READ (In, *) nuzf
            IF ( nuzf.LT.0 ) THEN
            WRITE (IOUT, 9016) Kkper
 9016       FORMAT (/1X, 'USING ROOT ACTIVITY FROM PREVIOUS',
     +              ' STRESS PERIOD. CURRENT PERIOD IS: ', I7)
            ELSE            
C12-----READ IN ARRAY FOR ROOT PRESSURE HEAD.
            IF (iunstr.eq.0) THEN
              CALL U2DREL(TEMP(:,:), aname(7), NROW, NCOL, 0, In, IOUT)
              CALL col_row2node(NCOL, NROW, ROOTACT, TEMP)
            ELSE
              CALL U2DREL_1D(ROOTACT,ANAME(7),1,MXNDUZF,0,IN,IOUT)
            END IF
          END IF
        END IF
      END IF
C
C14------INITIALIZE UNSATURATED ZONE IF ACTIVE.
C
C15------SET FLAGS FOR STEADY STATE OR TRANSIENT SIMULATIONS.
!      IF ( Kkper.GT.2 ) THEN           !changed this to allow for multiple SS periods
!        iflginit = 0
!      ELSE IF ( Kkper.EQ.1 ) THEN
      IF ( Kkper.EQ.1 ) THEN
        iflginit = 1
      ELSE IF ( iss.EQ.0 .AND. ISSFLG(Kkper-1).NE.0 ) THEN
        iflginit = 2
      ELSE
        iflginit = 0   
      END IF
      IF ( UZFRESTART > 0 ) iflginit = 0
      IF ( iflginit.GE.1 ) THEN
C
C--------NUZTOP EQUAL 4 SO SET LAYNUM ARRAY
C
        IF ( NUZTOP.EQ.4 .AND. KKPER.EQ.1 ) CALL SETLAY(1)
        l = 0
        DO N = 1, MXNDUZF
          ir = IUZHOLD(1, N)
          ic = IUZHOLD(2, N)
          NN = USGCELL(N)
          VKS_DBLE = DBLE( VKS(N) )
          THTS_DBLE = dble(THTS(N))
          THTI_DBLE = dble(THTS(N))
          land = ABS(IUZFBND(N))
          IF ( land.GT.0 ) THEN
            l = l + 1
C
C16-----SEARCH FOR UPPERMOST ACTIVE CELL.
            IF ( IUZFBND(N).GT.0 ) THEN
              il = 0 
              IF ( NUZTOP.EQ.1 .OR. NUZTOP.EQ.2 ) THEN
                il = IUZFBND(N)
                IF ( il.GT.0 ) THEN
                  IF ( IBOUND(node).LT.1 ) il = 0
                ELSE
                  il = 0
                END IF
              ELSE IF ( NUZTOP.EQ.3 .OR. NUZTOP.EQ.5) THEN
                ill = 1
                il = 0
                DO WHILE ( ill.LT.nlayp1 )
                  node = (ill-1)*NROW*NCOL + (ir-1)*NCOL + ic
                  IF ( IBOUND(node).GT.0 ) THEN
                    il = ill
                    EXIT
                  ELSE IF ( IBOUND(node).LT.0 ) THEN
                    EXIT
                  END IF
                  ill = ill + 1
                END DO
              ELSE IF ( NUZTOP.EQ.4 ) THEN
                IL = LAYNUM(N)  
              END IF
C
C16B-----SEARCH FOR UPPER MOST ACTIVE CELL WITH A WATER LEVEL.
              ilay = il
              IF ( il.GT.0 ) THEN
                h = HNEW(NN)
                land = ABS(IUZFBND(N))
                if ( NUZTOP == 5 ) then
                  land = il
                  il = ABS(IUZFBND(N))
                end if
crgn changed HNEW(NN) to h in next line.
                HLDUZF(N) = h
                IF ( IBOUND(node).LT.0 ) IUZFBND(N) = 0
                IF ( IUZFOPT.GT.0 ) THEN
C
C17-----SET CELL TOP.
! RGN changed BOTM(ic, ir, 0) to BOTM(ic, ir, land-1) 1/28/2010
                  IF ( land.GT.0 ) THEN
                    node = (land-2)*NROW*NCOL + (ir-1)*NCOL + ic
                    celtop = TOP(node) - (0.5d0 * surfdep_dble)
                  ELSE
                    celtop = TOP(N) - (0.5d0 * surfdep_dble)
                  END IF
!rsr                  celtop = TOP(land) - 0.5d0 * surfdep_dble
C
C18-----SKIP IF CELL IS OUTSIDE ACTIVE BOUNDARY OR IS NOT WATER TABLE.
! commented next line out to simulate unsat. flow over a portio of area.
!                  IF ( il.LT.1 ) IUZFBND(N) = 0
C19-----INITIALIZE UZTHST ARRAY TO RESIDUAL WATER CONTENT.
C
                  thtrcell = THTR(N)
                  DO jk = 1, NWAV
                    UZTHST(jk, N) = thtrcell
                  END DO
C
C20-----INITIALIZE UNSATURATED ZONE ARRAYS FOR FIRST STRESS PERIOD.
                  IF ( iflginit.EQ.1 ) THEN
                    IF ( celtop.GT.h ) THEN
                      UZDPST(1, N) = (celtop-h)
C
C21-----CALCULATE INITIAL WATER CONTENT AND FLUX IF STEADY STATE.

                     IF ( iss.NE.0 ) THEN
                        IF ( ITHTIFLG.GT.0 ) THEN
                          topeq = THTI_DBLE - thtrcell
                          IF ( topeq.LT.0.0d0 ) topeq = 0.0d0
                          UZFLST(1, N) = VKS_DBLE*
     +                       (topeq/(THTS_DBLE-thtrcell))**EPS(N)
                          UZTHST(1, N) = THTI_DBLE
                        ELSE
                          fcheck = FINF(N)
                          if ( fcheck > VKS(N) ) fcheck = VKS(N)
                          UZFLST(1, N) = dble(fcheck)
                          UZTHST(1, N) = (((UZFLST(1, N)/VKS_DBLE)**
     +                    (1.0/EPS(N)))*(THTS_DBLE-thtrcell))
     +                                 + thtrcell
                          topeq = UZTHST(1, N) - thtrcell  
                        END IF
                        IF ( UZTHST(1, N)-thtrcell.LT.0.0D0 )
     +                       UZTHST(1, N) = thtrcell
C
C22-----SET INITIAL WATER CONTENT TO THTI AND CALCULATE FLUX IF 
C         TRANSIENT.
                      ELSE
                        UZTHST(1, N) = THTI_DBLE
                        topeq = UZTHST(1, N) - thtrcell
                        IF ( topeq.LT.0.0D0 ) topeq = 0.0
                        IF ( topeq.GT.0.0D0 ) THEN
                          bottom = THTS(N) - thtrcell
                          UZFLST(1, N) = VKS_DBLE*(topeq/bottom)
     +                                   **EPS(N)
                        END IF
                      END IF
                      IF ( UZTHST(1, N).LT.thtrcell ) UZTHST(1, N)
     +                     = thtrcell
C
C23-----CALCULATE VOLUME OF WATER STORED IN UNSATURATED ZONE.
                      IF ( topeq.GT.0.0D0 ) THEN
                        IF ( iss.EQ.0 ) UZSTOR(N) = UZDPST(1, N)
     +                       *topeq*AREA(NN)
                        UZSPST(1, N) = 0.0D0
                        UZOLSFLX(N) = UZFLST(1, N)
                      ELSE
                        UZSTOR(N) = 0.0D0
                        UZFLST(1, N) = 0.0D0
                        UZSPST(1, N) = 0.0D0
                        UZOLSFLX(N) = 0.0D0
                      END IF
C
C24-----IF NO UNSATURATED ZONE, SET ARRAY VALUES TO ZERO EXEPT WHEN
C         STEADY STATE, THEN SET UZFLST ARRAY TO INFILRATION RATE.
                    ELSE
                      IF ( iss.NE.0 ) THEN
                        fcheck = FINF(N)
                        if ( fcheck > VKS(N) ) fcheck = VKS(N)
                        UZFLST(1, N) = DBLE(fcheck)
                      ELSE
                        UZFLST(1, N) = 0.0D0
                      END IF
                      UZDPST(1, N) = 0.0D0
                      UZSPST(1, N) = 0.0D0
                      UZTHST(1, N) = thtrcell
                      UZSTOR(N) = 0.0D0
cupdate       
                      fcheck = FINF(N)
                      if ( fcheck > VKS(N) ) fcheck = VKS(N)
                      UZOLSFLX(N) = DBLE(fcheck)
                    END IF
                    IF( RTSOLUTE.GT.0 ) THEN
                      DO I = 1, NLAY
                        NN = LAYNUMS(N,I)
                        IF ( IBOUND(NN).LT.1 .OR. 
     +                       HNEW(NN).LT.BOT(NN)) THEN
                           GRIDSTOR(NN) = (UZTHST(1, N)-thtrcell)*
     +                                    (TOP(NN)-BOT(NN))
                        ELSEIF ( HNEW(NN).LT.TOP(NN)) THEN
                           GRIDSTOR(NN) = 
     +                      (UZTHST(1, N)-thtrcell)*(TOP(NN)-HNEW(NN))
                        ELSE
                          GRIDSTOR(NN) = 0.0D0
                        END IF
                      END DO
                    END IF
C
C25-----INITIALIZE ARRAYS FOR A TRANSIENT PERIOD THAT FOLLOWS A
C         STEADY STATE PERIOD IN STRESS PERIOD 1.
                  ELSE IF ( iflginit.EQ.2 ) THEN
                    IF ( celtop.GT.h ) THEN
                      UZDPST(1, N) = celtop - h
                      HLDUZF(N) = h
C
C26-----CALCULATE INITIAL WATER CONTENT AND FLUX FROM STEADY STATE
C         SIMULATION.
                      IF ( UZFLST(1, N).LT.0.0D0 ) UZFLST(1, N) = 0.0D0
                      IF ( ITHTIFLG.GT.0 ) THEN
                        topeq = THTI(N) - thtrcell
                        IF ( topeq.LT.0.0D0 ) topeq = 0.0D0
                        UZFLST(1, N) = VKS_DBLE*
     +                     (topeq/(THTS_DBLE-thtrcell))**EPS(N)
                        UZTHST(1, N) = THTI_DBLE
                      ELSE
                        UZTHST(1, N) = (((UZFLST(1, N)/VKS_DBLE)**
     +                    (1.0/EPS(N)))*(THTS_DBLE-thtrcell))
     +                             + thtrcell
                      END IF
                      IF ( UZTHST(1, N).LT.thtrcell ) UZTHST(1, N)
     +                     = thtrcell
                      topeq = UZTHST(1, N) - thtrcell
                      IF ( topeq.LT.0.0D0 ) topeq = 0.0D0
                      IF ( topeq.LT.1.0D-5 ) UZFLST(1, N) = 0.0D0
                      IF ( topeq.GT.1.0D-5 ) THEN
                        UZSTOR(N) = UZDPST(1, N)*topeq*AREA(NN)
                        UZSPST(1, N) = 0.0D0
                        UZOLSFLX(N) = UZFLST(1, N)
C
C27-----IF NO UNSATURATED ZONE, SET ARRAYS VALUES TO ZERO.
                      ELSE
                        UZSTOR(N) = 0.0D0
                        UZFLST(1, N) = 0.0D0
                        UZSPST(1, N) = 0.0D0
                        UZOLSFLX(N) = 0.0D0
                      END IF
                    ELSE
                      UZDPST(1, N) = 0.0D0
                      UZFLST(1, N) = 0.0D0
                      UZSPST(1, N) = 0.0D0
                      UZTHST(1, N) = thtrcell
                      UZSTOR(N) = 0.0D0
                      UZOLSFLX(N) = 0.0D0
                    END IF
                    IF( RTSOLUTE.GT.0 ) THEN
                      DO I = 1, NLAY
                        NN = LAYNUMS(N,I)
                        IF ( IBOUND(NN).LT.1 .OR.
     +                      HNEW(NN).LT.BOT(NN)) THEN
                           GRIDSTOR(NN) = (UZTHST(1, N)-thtrcell)*
     +                          (TOP(NN)-BOT(NN))
                        ELSEIF ( HNEW(NN).LT.TOP(NN) ) THEN
                           GRIDSTOR(NN) = 
     +                        (UZTHST(1, N)-thtrcell)*(TOP(NN)-HNEW(NN))
                        ELSE
                          GRIDSTOR(NN) = (THTS_DBLE-thtrcell)*
     +                        (TOP(NN)-BOT(NN))
                        END IF
                      END DO
                    END IF
                  END IF
                END IF
              END IF
            END IF
          END IF
        END DO
      END IF
C
C28-----RETURN.
      RETURN
      END SUBROUTINE GWF2UZF7RPu1
C
C
C-------SUBROUTINE GWF2UZF7ADu1
      SUBROUTINE GWF2UZF7ADu1(In, KKPER, KKSTP)
C     ******************************************************************
C     SET LAYER FOR GROUNDWATER RECHARGE AND DISCHARGE
C     ******************************************************************
      USE GWFUZFMODULE
!      USE GLOBAL,       ONLY: NCOL, NROW, NLAY, IOUT, ISSFLG, IBOUND, 
!     +                        HNEW
!      USE GLOBAL,       ONLY: IUNSTR, NODLAY
      IMPLICIT NONE
C     -----------------------------------------------------------------
C     SPECIFICATIONS:
C     -----------------------------------------------------------------
C     ARGUMENTS
C     -----------------------------------------------------------------
      INTEGER In, Kkper, kkstp
C     -----------------------------------------------------------------
C     LOCAL VARIABLES
C     -----------------------------------------------------------------
!      DOUBLE PRECISION h
!      INTEGER :: IC, IR, IL, ILL, LL, IBND
C     -----------------------------------------------------------------
C
      IF ( NUZTOP.NE.4 ) RETURN
C1------SET POINTERS FOR THE CURRENT GRID.
C      
C2------CALL SETLAY TO SET GWF LAYER
C       FOR EACH TIME STEP.
C
      IF ( KKPER+KKSTP > 2 ) CALL SETLAY(KKSTP)
      END SUBROUTINE GWF2UZF7ADu1
C
C
C-------SUBROUTINE SETLAY
      SUBROUTINE SETLAY(kkstp)
C     ******************************************************************
C     SET LAYER FOR GROUNDWATER RECHARGE AND DISCHARGE
C     ******************************************************************
      USE GWFUZFMODULE
      USE GLOBAL,       ONLY: IOUT, NLAY, IBOUND, LAYNOD, HNEW, BOT
      IMPLICIT NONE
C     -----------------------------------------------------------------
C     SPECIFICATIONS:
C     -----------------------------------------------------------------
C     ARGUMENTS
C     -----------------------------------------------------------------
C     -----------------------------------------------------------------
C     LOCAL VARIABLES
C     -----------------------------------------------------------------
      INTEGER :: IL, ILL, IBND, KKSTP, ILACTIVE, N, NN, NN1
      DOUBLE PRECISION :: S1, S2
C     -----------------------------------------------------------------
C      
C1------SET LAYER NUMBER FOR UZF RECHARGE/DISCHARGE
C       FOR BEGINNING OF EACH TIME STEP
          DO N = 1, MXNDUZF
            ibnd = IUZFBND(N)
            ill = NLAY 
            IF ( ibnd*ibnd > 0 ) THEN
              ilactive = 0
              DO WHILE ( ill > 0 )
                NN = LAYNUMS(N,ill)
                IF ( IBOUND(NN) > 0 ) THEN
                  S1 = HNEW(NN) - BOT(NN)
                  S2 = ZEROD15
                  if ( ilactive == 0 ) ilactive = ill
                  IF ( ill < NLAY) THEN
                    NN1 = LAYNUMS(N,ill+1)
                    IF ( IBOUND(NN) > 0 ) S2 = HNEW(NN1) - BOT(NN)
                  END IF
                 
                  IF ( S1 > NEARZERO .AND. S2 > NEARZERO ) il = ill
                END IF
                ill = ill - 1
              END DO
              NN = LAYNUMS(N,il)
              IF ( IBOUND(NN) == 0 .AND. ilactive > 0 ) il = ilactive
              IF ( IBOUND(NN) == 0 ) THEN
                WRITE (IOUT, 9012) NN
 9012   FORMAT (1X, '---ERROR---UZF cell connected to inactive cells ', 
     +          'USG Cell: ',i10)
                CALL USTOP(' ')
              END IF
            END IF
            LAYNUM(N) = IL
            USGCELL(N) = NN
            LAYNUM(N) = LAYNOD(NN)
          END DO
      END SUBROUTINE SETLAY
C
C--------SUBROUTINE GWF2UZF7FMu1
C SWR - JDH ADDED Iunitswr
      SUBROUTINE GWF2UZF7FMu1(Kkper, Kkstp, Kkiter, Iunitsfr, Iunitlak, 
     +                      Iunitnwt,Iunitswr)
C     ******************************************************************
C     COMPUTE UNSATURATED ZONE FLOW AND STORAGE, RECHARGE, ET, AND
C     SURFACE LEAKAGE AND ADD OR SUBTRACT TERMS RHS AND HCOF
!--------REVISED FOR MODFLOW-2005 RELEASE 1.9, FEBRUARY 6, 2012
C     ******************************************************************
      USE GWFUZFMODULE
      USE GLOBAL,       ONLY: NLAY, HNEW, ISSFLG, BOT, TOP, IBOUND, 
     +                        HCOF, RHS, ITMUNI,
     +                        LAYNOD,AMAT,RHS,IA, AREA, NROW,NCOL
      USE GWFBASMODULE, ONLY: DELT, HDRY
      USE GWFLAKMODULE, ONLY: LKARR1, STGNEW
!      USE GWFAGMODULE, ONLY: DIVERSIONIRRUZF,NUMIRRDIVERSION,
!     +                        WELLIRRUZF,NUMIRRWEL

      IMPLICIT NONE
C     -----------------------------------------------------------------
C     SPECIFICATIONS:
C     -----------------------------------------------------------------
C     FUNCTIONS
C     -----------------------------------------------------------------
C     ARGUMENTS
C     -----------------------------------------------------------------
      INTEGER Kkper, Iunitsfr, Iunitlak, Kkstp, Kkiter
      INTEGER Iunitnwt, Iunitswr
C     -----------------------------------------------------------------
C     LOCAL VARIABLES
C     -----------------------------------------------------------------
      REAL epsilon, rootdp, ths, wiltwc
      REAL finfsaveadd, fks_sngl
      INTEGER il, ill, iset, iss, iwav, l, numwaves, N, NN, IC, IR,
     +        land, idelt, ik, extflg !, idr, i
      INTEGER lakflg, lakid, ibnd, nlayp1, lakflginf, node
      DOUBLE PRECISION oldsflx, surflux, dlength, h, celtop, deltinc,
     +                 zoldist, totflux, etact, rateud, hld, htest1,
     +                 htest2, thr, cellarea, fact, finfhold, finfact,
     +                 totfluxtot, totetact, csep, csepmx,seepoutcheck,
     +                 rhsnew, hcofold, hcofnew, rhsold, fkseep, fks,
     +                 fkreject, zero, extdp, celthick
!!     +                 dcsep
!!     +                 rhsnew, hcofold, hcofnew, rhsold, bbot, ttop, 
!!     +                 dcsep
      DOUBLE PRECISION s, x, c, etgw, trhs, thcof, hh, dET ! , etdp
C     -----------------------------------------------------------------
C
C2------LOOP THROUGH UNSATURATED ZONE FLOW CELLS.
      iss = ISSFLG(Kkper)
      fact = 1.0D0
      zero = 0.0D0
      deltinc = DELT
      idelt = 1
      finfhold = zero
      extdp = zero
      extflg = 0
      nlayp1 = NLAY + 1
      IF ( IETFLG.GT.0 ) THEN                      
        IF ( ITMUNI.EQ.1 ) THEN
          fact = 86400.0D0          
        ELSE IF ( ITMUNI.EQ.2 ) THEN
          fact = 1440.0D0           
        ELSE IF ( ITMUNI.EQ.3 ) THEN
          fact = 24.0D0             
        ELSE IF ( ITMUNI.EQ.4 ) THEN
          fact = 1.0D0              
        ELSE IF ( ITMUNI.EQ.5 ) THEN
          fact = 1.0D0/(365.0D0)    
        END IF                      
        idelt = INT(DELT/fact)   
        IF ( idelt.LT.1 )THEN
          idelt=1
          deltinc = DELT
        ELSE
          deltinc = DELT/idelt
        END IF    
      ELSE                          
        deltinc = DELT              
        idelt = 1                   
      END IF
      IF ( deltinc.GT.DELT ) THEN
        deltinc = DELT
        idelt = 1
      END IF
C set excess precipitation to zero for integrated (GSFLOW) simulation
      IF ( IGSFLOW.GT.0 .and. Isavefinf == 0 ) EXCESPP = 0.0
      DO N = 1, MXNDUZF
        NN = USGCELL(N)
        land = ABS(IUZFBND(N))
        il = LAYNOD(NN)
        etgw = zero
        c = zero
        etact = zero
        rhsnew = zero
        rhsold = zero
        hcofnew = zero
        hcofold = zero
        EXCESPP(N) = 0.0
        ibnd = IUZFBND(N)
        IF ( abs(ibnd) > 0 ) THEN
        fks = DBLE( VKS(N) )
        fkreject = fks
        fkseep = fkreject
        IF ( Iseepreject > 0 .and. IGSFLOW == 0 ) fkseep =dble(surfk(N))
        IF ( Isurfkreject > 0 ) fkreject = dble(surfk(N))
        finfsaveadd = 0.0
        finfhold = DBLE( FINF(N) )
! saving specified FINF in gsflow 5-8-2017
        IF ( Isavefinf+Igsflow == 2 ) THEN
          finfsaveadd = finfsave(N)
          finfhold  = finfhold + dble( finfsave(N) )
        END IF
! ADD SFR DIVERSION AS IRRIGATION (commented out for now)
        !IF ( Iunitsfr > 0 .AND. Iunitswr > 0 ) THEN
        !  IF ( NUMIRRDIVERSION > 0 ) 
     +  !       finfhold = finfhold + DIVERSIONIRRUZF(N)
        !ENDIF
! ADD WELL PUMPING AS IRRIGATION (commented out for now)
        !IF (Iunitswr > 0 ) THEN
        !  IF ( NUMIRRWEL > 0 ) finfhold = finfhold + WELLIRRUZF(N)
        !END IF
C set excess precipitation to zero for integrated (GSFLOW) simulation
        IF ( IGSFLOW.GT.0 .and. Isavefinf.EQ.0 ) THEN
          Excespp(N) = 0.0
        ELSEIF ( finfhold - fkreject > zero ) THEN
          EXCESPP(N) =  SNGL( (finfhold - fkreject)*AREA(N) )
          finfhold = fkreject
        ELSE
          EXCESPP(N) = 0.0
        ENDIF
!
        !land = ABS(ibnd)
        UZFETOUT(N) = 0.0
        SEEPOUT(N) = 0.0
        totflux = zero
        totfluxtot = zero
        totetact = zero
        finfact = finfhold
C
C3------SEARCH FOR UPPERMOST ACTIVE CELL.
        il = 0
        IF ( NUZTOP.EQ.1 .OR. NUZTOP.EQ.2 ) THEN
          il = ABS(ibnd)
          IF ( il.GT.0 ) THEN
            IF ( IBOUND(NN).LT.1 ) il = 0
          ELSE
            il = 0
          END IF
        ELSE IF ( NUZTOP.EQ.3 .OR. NUZTOP == 5) THEN
          ill = 1
          il = 0
          DO WHILE ( ill.LT.nlayp1 )
            node = (ill-1)*NROW*NCOL + N
            IF ( IBOUND(node).GT.0 ) THEN
              il = ill
              EXIT
            ELSE IF ( IBOUND(node).LT.0 ) THEN
              EXIT
            END IF
            ill = ill + 1
          END DO
        ELSEIF ( NUZTOP==4 ) THEN
          il = LAYNUM(N)
        END IF
        IF ( land.LT.0 ) land = ABS(land)
        IF ( land.EQ.0 ) land = 1
        IF ( ibnd.EQ.0 ) il = 0
        IF ( NUZTOP .EQ. 5 ) THEN
          land = il
          il = abs(IUZFBND(N))
        END IF

! Suppress seepout and ET beneath a lake
        lakflg = 0
        lakid = 0
        lakflginf = 0
! Need to change next line when lakes sit on land surface.
        IF ( Iunitlak.GT.0 ) THEN
          IF ( il.GT.1 ) THEN
!rsr            lakid = LKARR1(NN)  !7/9/2025 check this because it was il-1
            ir = IUZHOLD(1,il)
            ic = IUZHOLD(2, il)
            node = (il-2)*NROW*NCOL + (ir-1)*NCOL + ic
            lakid = LKARR1(node)
            extdp = DBLE(ROOTDPTH(N))
            IF ( lakid.GT.0 ) THEN
              lakflg = 1
              IF ( STGNEW(lakid).GT.TOP(NN) )
     +             lakflginf = 1
! Define land surface when lakes are present
              IF ( land.LT.il ) land = il   ! moved this into check for lake cell RGN 6/14/17
            END IF
            IF ( extdp .LT. ZEROD5 ) extflg = 1
          END IF
        END IF   
        IF ( il.GT.0 .AND. VKS(N).GT.NEARZERO ) THEN
          IF ( IBOUND(NN).GT.0 ) THEN
            h = HNEW(NN)
          ELSE IF ( IBOUND(NN).LT.1 .AND. il.LT.NLAY ) THEN
            node = (il)*NROW*NCOL + N
            h = HNEW(node)
          ELSE
            node = (NLAY-1)*NROW*NCOL + N
            h = BOT(node)
          END IF
          h = HNEW(NN)
          hld = HLDUZF(N)
! Added code to test for BCF or LPF
          IF ( ABS(SNGL(hld)-Hdry).LT.CLOSEZERO ) hld = h
          IF ( NUZTOP.EQ.1 ) THEN
            celtop = TOP(land) - (0.5d0 * surfdep_dble)
            celthick = sngl(TOP(land)) - BOT(N)
          ELSE
            node = (land-1)*NROW*NCOL + N
            celtop = TOP(node) - (0.5d0 * surfdep_dble)
            celthick = sngl(TOP(node)) - BOT(N)
          END IF
!          SEEPOUT(N) = 0.0
          cellarea = AREA(N)
          fks = dble( VKS(N) )
          IF ( Iseepreject > 0 ) then
            fkseep = dble( surfk(N) )
          ELSE
            fkseep = dble( VKS(N) )   
          END IF
          IF ( IUZFOPT.GT.0 ) THEN
            ths = THTS(N)
            thr = THTR(N)
            epsilon = EPS(N)
          END IF
          htest1 = h - celtop
          htest2 = hld - celtop
! Don't simulate infiltration and runoff for an inundated lake cell
          IF ( lakflginf .EQ. 1 .AND. htest1.GT.zero ) THEN
            finfhold = zero
            finfact = zero
          END IF
          IF ( surfdep_dble.GT.ZEROD15 )
     +       finfact = (finfhold/surfdep_dble)*((celtop+surfdep_dble)-h)
          IF ( finfact.LT.zero ) finfact = zero
          IF ( finfact.GT.finfhold ) finfact = finfhold
          IF ( htest1.LT.-CLOSEZERO .OR. htest2.LT.-CLOSEZERO ) THEN
            IF ( IUZFOPT.GT.0 .AND. iss.EQ.0 ) THEN
              IF ( ibnd.GT.0 ) THEN
                totfluxtot = zero
                totetact = zero
C
C4------RESET ALL UNSATRATED ZONE CELLS TO PREVIOUS CONDITIONS.
                iset = 1
                numwaves = NWAVST(N)
                IF ( htest2.GE.zero ) THEN
                  DO iwav = iset, iset + 5
                    UZTHST(iwav, N) = thr
                    UZDPST(iwav, N) = zero
                    UZSPST(iwav, N) = zero
                    UZFLST(iwav, N) = zero
                    ITRLST(iwav, N) = 0
                    LTRLST(iwav, N) = 0
                  END DO
                END IF
                DO iwav = iset, iset+numwaves-1
                  UZTHIT(iwav) = UZTHST(iwav, N)
                  UZDPIT(iwav) = UZDPST(iwav, N)
                  UZSPIT(iwav) = UZSPST(iwav, N)
                  UZFLIT(iwav) = UZFLST(iwav, N)
                  ITRLIT(iwav) = ITRLST(iwav, N)
                  LTRLIT(iwav) = LTRLST(iwav, N)
                END DO
C
C5------CALL UZFLOW TO ROUTE WAVES FOR LATEST ITERATION.
                IF ( htest1 .LT. zero ) THEN
                  dlength = celtop - h
                  IF ( dlength.LT.zero ) dlength = zero
                ELSE
                  dlength = zero
                END IF
                zoldist = UZDPST(iset, N)
                IF ( zoldist.LT.zero ) zoldist = zero
! Suppress unsaturated ET beneath a lake
                IF ( IETFLG.GT.0 .AND. lakflginf.NE.1 ) THEN
                  rootdp = ROOTDPTH(N)
                  IF ( rootdp.LT.Closezero ) THEN
                    rateud = zero
                  ELSE
                    rateud = PETRATE(N)/DBLE(rootdp)
                  END IF
                  wiltwc = 0.0
                  IF ( IUZFOPT.GT.0 ) wiltwc = WCWILT(N)
                ELSE
                  rateud = zero
                  rootdp = 0.0
                  wiltwc = 0.0
                END IF
                IF ( extflg == 1 ) then
                  rateud = zero
                  rootdp = 0.0
                  wiltwc = 0.0
                END IF
                surflux = finfact
                oldsflx = UZOLSFLX(N)
                DO ik = 1, idelt
                  totflux = zero
                  etact = zero
                  fks_sngl = sngl(fks)
                  CALL UZFLOW2(l, surflux, dlength,zoldist, 
     +                     UZDPIT(:),UZTHIT(:), UZFLIT(:), 
     +                     UZSPIT(:), ITRLIT(:), LTRLIT(:), 
     +                     totflux, numwaves, thr, ths,fks_sngl,epsilon,
     +                     oldsflx, iset, rateud, etact, wiltwc, 
     +                     rootdp, deltinc, ic, ir, land, h, 
     +                     celtop, 0, kkper)
                  totfluxtot = totfluxtot + totflux
                  totetact = totetact + etact
                  zoldist = dlength
                END DO
                totflux = totfluxtot
                etact = totetact
                UZFETOUT(NN) = etact*cellarea
                IF ( totflux.LT.zero ) THEN
                  totflux = zero
                ELSE
                  RHS(NN) = RHS(NN) - (totflux*cellarea/DELT)
                END IF
              ELSE
                IF ( finfact.LT.finfhold ) THEN
                  csep  = cellarea*finfhold/surfdep_dble
                  RHS(NN) = RHS(NN) -  csep*(celtop+surfdep_dble)
                  AMAT(IA(NN)) = AMAT(IA(NN)) - csep
                  HCOF(NN) = HCOF(NN) - csep  
                ELSE 
                  RHS(NN) = RHS(NN) - cellarea*finfhold

                END IF
                etact = zero
              END IF
            ELSE
              IF ( finfact.LT.finfhold .AND. finfact.GT.CLOSEZERO ) THEN
                csep  = cellarea*finfhold/surfdep_dble
                RHS(NN) = RHS(NN) - csep*(celtop+surfdep_dble)   
                AMAT(IA(NN)) = AMAT(IA(NN)) - csep
                HCOF(NN) = HCOF(NN) - csep  
              ELSE 
                RHS(NN) = RHS(NN) -
     +                            cellarea*finfact
              END IF
              etact = zero
            END IF
          ELSE
            IF ( finfact.GT.ZEROD15 ) THEN 
              IF ( surfdep_dble.GT.ZEROD15 ) THEN
                IF ( finfact.LT.finfhold ) THEN
                  csep  = cellarea*finfhold/surfdep_dble
                  RHS(NN) = RHS(NN) -  csep*(celtop+surfdep_dble)
                  AMAT(IA(NN)) = AMAT(IA(NN)) - csep    
                  HCOF(NN) = HCOF(NN) - csep  
                ELSE 
                  RHS(NN) = RHS(NN) - cellarea*finfhold
                END IF         
!             ELSE
!               REJ_INF(N) = SNGL( cellarea * finfhold )
              END IF
              etact = zero
            END IF
          END IF
          REJ_INF(N) = SNGL( cellarea * (finfhold-finfact) ) !EDM
C
C6------GROUNDWATER IS DISCHARGING TO LAND SURFACE.

          IF ( Iseepsupress.EQ.0 ) THEN
            IF ( htest1.GT.-ZEROD15 ) THEN
! Suppress seepout beneath a lake
              IF ( lakflg.NE.1 ) THEN
                csepmx = fkseep*cellarea/(0.5D0*celthick)
                csep = (csepmx/surfdep_dble)*(h-celtop)
                IF ( csep .GT. csepmx ) csep = csepmx
                IF ( csep .LT. zero ) csep = zero
                seepoutcheck = (h-celtop)*csep 
                IF ( seepoutcheck.GT.ZEROD15 ) THEN
                  RHS(NN) = RHS(NN) - csep*celtop
                  AMAT(IA(NN)) = AMAT(IA(NN)) - csep
                  HCOF(NN) = HCOF(NN) - csep  
                  SEEPOUT(N) = seepoutcheck
                  IF ( Iunitnwt.GT.0 ) THEN
                    IF ( csep.GT.ZEROD15 .AND. 
     +               csepmx-csep.GT.ZEROD15 ) THEN
! Derivative for RHS
                   AMAT(IA(NN)) = AMAT(IA(NN)) +
     +                            (csepmx/surfdep_dble)*celtop
! Derivative for HCOF
                      HCOF(NN) = HCOF(NN) - (h*csepmx/surfdep_dble) !RSR ???
                    END IF
                  END IF
                END IF
              END IF
            END IF
          END IF
          REJ_INF(N) =SNGL( cellarea * ( finfhold - finfact ) )
C7------CALCULATE ET DEMAND LEFT FOR GROUND WATER.
          IF ( IETFLG.GT.0 .AND. lakflginf.NE.1 ) THEN
            s = celtop
            x = DBLE( ROOTDPTH(N) )
            c = ( DBLE(PETRATE(N)) - etact/DELT )*CELLAREA
            hh = H
            IF ( c.LT.zero ) c = zero
            call simuzet(etopt,smoothet,hh,s,x,c,trhs,thcof,dET,etgw)
            GWET(N) = etgw          !RGN 8/24/2020
            RHS(NN) = RHS(NN) + trhs
            AMAT(IA(NN)) = AMAT(IA(NN)) + thcof
! Derivative for RHS
            IF ( Iunitnwt.GT.0 )Then
              AMAT(IA(NN)) = AMAT(IA(NN)) - dET*DBLE(etgw)
            END IF
          END IF
        END IF
      END IF
      END DO
C
C8------ADD OVERLAND FLOW TO STREAMS, LAKES AND CONDUITS. 
      IF ( IRUNFLG.GT.0 .AND. (Iunitsfr.GT.0.OR.
     +     Iunitlak.GT.0.OR.Iunitswr.GT.0) )
     +     CALL SGWF2UZF7OLF(Iunitsfr, Iunitlak, Iunitswr)

C9------RETURN.
      RETURN
      END SUBROUTINE GWF2UZF7FMu1
C SWR - JDH CHANGED SUBROUTINE TO ADD OVERLAND FLOW TO SWR
C
C--------SUBROUTINE SGWF2UZF7OLF
      SUBROUTINE SGWF2UZF7OLF(Iunitsfr, Iunitlak, Iunitswr)
C     ******************************************************************
C     ASSIGN OVERLAND RUNOFF AS INFLOW TO STREAMS AND LAKES
!--------REVISED FOR MODFLOW-2005 RELEASE 1.9, FEBRUARY 6, 2012
C     ******************************************************************
      USE GWFUZFMODULE, ONLY: IRUNBND, SEEPOUT, EXCESPP, TOTRUNOFF,
     +                        REJ_INF, IRUNBIG, IGSFLOW, IUZFBND,
     +                        MXNDUZF, USGCELL
      USE GWFSFRMODULE, ONLY: NSS, NSTRM, ISTRM, SEG, STRM
      USE GWFLAKMODULE, ONLY: NLAKES, OVRLNDRNF
      IMPLICIT NONE
C     -----------------------------------------------------------------
C     SPECIFICATIONS:
C     -----------------------------------------------------------------
C     ARGUMENTS
C     -----------------------------------------------------------------
      INTEGER Iunitsfr, Iunitlak
      INTEGER Iunitswr
C     -----------------------------------------------------------------
C     LOCAL VARIABLES
C     -----------------------------------------------------------------
      INTEGER i, nseg, irun, NN, land, N
      REAL rchlen, seglen, gwrunof, seepout1
C     -----------------------------------------------------------------
C1-----INITIALIZE OVERLAND RUNOFF TO STREAMS AND LAKES TO ZERO.
      gwrunof = 0.0
      TOTRUNOFF = 0.0D0
C
C2-----OVERLAND RUNOFF TO STREAMS FROM UZF SEPARATE FROM 
C        OVERLAND RUNOFF SPECIFIED FOR STREAMS.
      IF ( Iunitsfr.GT.0 ) THEN
        DO i = 1, NSS
          SEG(26, i) = 0.0
        END DO
        DO i = 1, NSTRM
          STRM(24, i) = 0.0
        END DO
      END IF
      IF ( Iunitlak.GT.0 ) THEN
C
C3------OVERLAND RUNOFF TO LAKES SET TO ZERO EVEN IF
C        VALUE IS SPECIFIED FOR A LAKE.
        OVRLNDRNF = 0.0
      END IF
C     
C3A----IF PRMS ACTIVE THEN RETURN
      IF ( IGSFLOW.NE.0 )RETURN
C
C4------LOOP THROUGH IRUNBND ARRAY AND ADD SEEPOUT PLUS EXCESSPP TO
C         CORRECT STREAM SEGMENT OR LAKE.
      DO N = 1, MXNDUZF
        NN = USGCELL(N)
        land = ABS(IUZFBND(N))
        IF ( ABS(land).GT.0 ) THEN
          seepout1 = SEEPOUT(N) + EXCESPP(N) + REJ_INF(N)
          TOTRUNOFF = TOTRUNOFF + DBLE(seepout1)
          IF ( seepout1.GT.0.0 ) THEN
            irun = IRUNBND(N)
C-------------SFR AND SWR REACHES
            IF ( irun.GT.0 ) THEN
              IF ( Iunitsfr.GT.0 ) THEN
                IF ( irun.LE.NSS ) THEN
                  SEG(26, irun) = SEG(26, irun) + seepout1
                END IF
              END IF
!              IF ( Iunitswr.GT.0 ) THEN
!                CALL GWF2SWR7EX_V(1,irun,seepout1)  !FILL QUZFLOW IN SWR SUBROUTINE
!              END IF
C-------------LAK REACHES
            ELSE IF ( irun.LT.0 ) THEN
              IF ( Iunitlak.GT.0 ) THEN
                IF ( ABS(irun).LE.NLAKES ) THEN
                  OVRLNDRNF(ABS(irun)) = OVRLNDRNF(ABS(irun)) + seepout1
                END IF
              END IF
            END IF
          END IF
          END IF
          SEEPOUT(N) = 0.0
      END DO
C
Ctemp------add runoff only to last reach in a segment for P.Juckem
      !IF ( Iunitsfr.GT.0 ) THEN
      !  irchcheck = 0
      !  nsegold = 1
      !  DO i = 1, NSTRM
      !    nseg = ISTRM(4, i)
      !    if ( nsegold.NE.nseg ) irchcheck = 1
      !    nsegold = nseg
      !    seglen = SEG(1, nseg)
      !    gwrunof = SEG(26, nseg)
      !    rchlen = STRM(1, i)
      !    IF ( ISEG(4, nseg).EQ.irchcheck ) STRM(24, i) = gwrunof
      !    irchcheck = irchcheck + 1
      !  END DO
      !END IF
C
C5------PROPORTION RUNOFF TO REACHES ON BASIS OF STREAM LENGTH.
      IF ( Iunitsfr.GT.0 ) THEN  !rgn original code commented out for Paul Juckem
        DO i = 1, NSTRM
          nseg = ISTRM(4, i)
          seglen = SEG(1, nseg)
          gwrunof = SEG(26, nseg)
          rchlen = STRM(1, i)
          STRM(24, i) = gwrunof*(rchlen/seglen)
        END DO
      END IF
C
C6-----RETURN.
      RETURN
      END SUBROUTINE SGWF2UZF7OLF
C
C------SUBROUTINE GWF2UZF7BDu1
      SUBROUTINE GWF2UZF7BDu1(Kkstp, Kkper, Iunitlak, Iunitsfr)
C     ******************************************************************
C     CALCULATE VOLUMETRIC BUDGETS FOR RECHARGE, ET, AND SURFACE LEAKAGE
!--------REVISED FOR MODFLOW-2005 RELEASE 1.9, FEBRUARY 6, 2012
C     ******************************************************************
      USE GWFUZFMODULE
      USE GLOBAL,       ONLY: NCOL, NROW, NLAY, IOUT, ISSFLG, IBOUND, 
     +                        AREA, HNEW, BUFF, BOT, TOP,
     +                        ITMUNI
      USE GWFBASMODULE, ONLY: ICBCFL, IBUDFL, TOTIM, PERTIM, DELT, MSUM,
     +                        VBNM, VBVL, HNOFLO, HDRY
      USE GWFLAKMODULE, ONLY: LKARR1, STGNEW, LAKSEEP
!      USE GWFAGMODULE, ONLY: DIVERSIONIRRUZF, NUMIRRDIVERSION, 
!     +                        WELLIRRUZF, NUMIRRWEL
      USE GWFSFRMODULE, ONLY: FNETSEEP
      IMPLICIT NONE
C     -----------------------------------------------------------------
C     SPECIFICATIONS:
C     -----------------------------------------------------------------
C     ARGUMENTS
C     -----------------------------------------------------------------
      INTEGER Kkper, Kkstp, Iunitlak, Iunitsfr
C     -----------------------------------------------------------------
C     LOCAL VARIABLES
C     -----------------------------------------------------------------
      DOUBLE PRECISION oldsflx, surflux, dlength, zoldist, totflux, fm, 
     +                 etact, rateud, htest1, htest2, h, hld, celtop,  
     +                 uzstorhold, hdif,fluxdif, thr,  
     +                 cellarea, prcntdif, depthsave
      DOUBLE PRECISION small, acumdif, aratdif, unsatvol, unsatrat,
     +                 cumdiff, ratedif, fact, totetact, totfluxtot,
     +                 deltinc, fkseep, trhs, thcof, hh, dET, s, x, c, 
     +                 etgw, fkreject, extdp
      DOUBLE PRECISION cumapplinf, dum1, dum2, zero, fhold, fks,
     +                 epsilon, totbet, csepmx, csep
      REAL avdpt, avwat, depthinc, fks_sngl, epsilon_sngl,
     +     eps_m1, ftheta1, ftheta2, finfsaveadd ! , etdp
      REAL fminn, gcumin, gcumrch, gdelstor, gdlstr, ghdif, 
     +     ghnw, ginfltr, grchr, gseep, gseepr, guzstore, prcntercum,
     +     prcnterrat
      REAL rootdp, ths, ratout2, fmax
      REAL finfact, finfhold, gcumapl, gaplinfltr
      REAL totalwc, totrin, totrot, totvin, totvot, volet, volflwtb, 
     +     volinflt, wiltwc, celthick
!      REAL error
      INTEGER ibd, ibduzf, ick, iftunit, igflg, ii, il, ill, ic, ir,
     +        iog, iset, iss, iuzcol, iuzn, iuzopt, iuzrat, iuzrow, 
     +        j, jj, jk, land, nwavm1, nwaves, idelt, ik, ll, ibnd, iret
      INTEGER k, kknt, l, loop, numwaves, numwavhld, nuzc, nuzr, jm1
      INTEGER lakflg, lakid, nlayp1, lakflginf, extflg, N, NN
      integer :: node, node2, node3
      DOUBLE PRECISION :: ratin, ratout, bigvl1, bigvl2
      CHARACTER(LEN=16) textrch, textet, textexfl, textinf !, textinf2
      CHARACTER(LEN=16) uzsttext, uzettext, uzinftxt, txthold,textrej
      CHARACTER(LEN=16) netrchtext, netdistext
      CHARACTER(LEN=17) val1, val2
      DATA textinf/'    UZF INFILTR.'/
!      DATA textinf2/'SFR-DIV. INFLTR.'/
      DATA textrch/'    UZF RECHARGE'/
      DATA textet/'           GW ET'/
      DATA textexfl/' SURFACE LEAKAGE'/
      DATA textrej/'       HORT+DUNN'/
      DATA uzinftxt/'    INFILTRATION'/
      DATA uzsttext/'  STORAGE CHANGE'/
      DATA uzettext/'          UZF ET'/
      DATA netrchtext/'     NETRECHARGE'/
      DATA netdistext/'    NETDISCHARGE'/
C     -----------------------------------------------------------------
      nlayp1 = NLAY + 1
C      
C2------INITIALIZE CELL BY CELL FLOW TERM FLAG (IBD) AND
C       ACCUMULATORS (RATIN AND RATOUT).
      ibd = 0
      ibduzf = 0
      zero = 0.0D0
      ratin = zero
      ratout = zero
      ratout2 = zero
      totbet = zero
      NSETS = 1
      cumapplinf = zero
      fact = 1.0D0
      extdp = zero
      extflg = 0
      IF ( IETFLG.GT.0 ) THEN                               
        IF ( ITMUNI.EQ.1 ) THEN
          fact = 86400.0D0          
        ELSE IF ( ITMUNI.EQ.2 ) THEN
          fact = 1440.0D0           
        ELSE IF ( ITMUNI.EQ.3 ) THEN
          fact = 24.0D0             
        ELSE IF ( ITMUNI.EQ.4 ) THEN
          fact = 1.0D0              
        ELSE IF ( ITMUNI.EQ.5 ) THEN
          fact = 1.0D0/(365.0D0)    
        END IF                                  
        idelt = INT(DELT/fact)   
        IF ( idelt.LT.1 )THEN
          idelt=1
          deltinc = DELT
        ELSE
          deltinc = DELT/idelt
        END IF
      ELSE
        deltinc = DELT
        idelt = 1
      END IF
      IF ( deltinc.GT.DELT ) THEN
        deltinc = DELT
        idelt = 1
      END IF
      iss = ISSFLG(Kkper)
      IF ( IUZFCB1.NE.0 ) ibd = ICBCFL
      IF ( IUZFCB2.NE.0 ) ibduzf = ICBCFL
      IUZFCB1 = ABS(IUZFCB1)
      IUZFCB2 = ABS(IUZFCB2)
C
C3------WRITE HEADER IF UNSATURATED STORAGE TERMS ARE SAVED.
C      IF(IBDUZF.EQ.1)
C      IF(IBDUZF.EQ.2)
C
C4------CLEAR BUFFERS.
CDEP 05/05/2006
      BUFF = HNOFLO
      UZTSRAT(iuzrat) = zero
      l = 0
      DO N = 1, MXNDUZF
        NN = USGCELL(N)
        land = ABS(IUZFBND(N))
        cellarea = AREA(NN)
        EXCESPP(N) = 0.0
        IF ( land > 0 ) then
        fks = dble( VKS(N) )
        fkreject = fks
        fkseep = fks
        IF ( Iseepreject > 0 ) fkseep = surfk(N)
        IF ( Isurfkreject > 0 ) fkreject = surfk(N)
        volinflt = zero
        finfsaveadd = 0.0
        finfhold = FINF(N)
! saving specified FINF in gsflow 5-8-2017
        IF ( Isavefinf+Igsflow == 2 ) THEN
          finfsaveadd = finfsave(N)
          !IF ( finfsaveadd - fkreject > 0.0 ) THEN
          !  finfsaveadd = fkreject - finfhold
          !  IF ( finfsaveadd < 0.0 ) finfsaveadd = 0.0
          !END IF
          finfhold  = finfhold + finfsave(N)
        END IF
! ADD SFR DIVERSION AS IRRIGATION
!        IF ( Iunitsfr > 0  .AND. Iunitswr > 0 ) THEN
!          IF ( NUMIRRDIVERSION > 0 ) 
!     +         finfhold = finfhold + DIVERSIONIRRUZF(N)
!        ENDIF
!        IF ( Iunitswr > 0 ) THEN
!          IF ( NUMIRRWEL > 0 ) finfhold = finfhold + WELLIRRUZF(N)
!        END IF
C set excess precipitation to zero for integrated (GSFLOW) simulation
        IF ( IGSFLOW.GT.0 .and. Isavefinf.EQ.0 ) THEN
          Excespp(N) = 0.0
        ELSEIF ( finfhold - fkreject > 0.0 ) THEN
          EXCESPP(N) =  (finfhold - fkreject)*sngl( cellarea )
          finfhold = fkreject
        ELSE
          EXCESPP(N) = 0.0
        ENDIF
        IF ( IUZFBND(N).EQ.0 ) finfhold = 0.0D0
        etgw = zero
        c = zero
        etact = zero
        totfluxtot = zero
        totetact = zero
        il = 1
        land = ABS(ibnd)
        finfact = finfhold
        REJ_INF(N) = 0.0
        SEEPOUT(N) = 0.0
C
C5-----SEARCH FOR UPPERMOST ACTIVE CELL.
        IF ( NUZTOP.EQ.1 ) THEN
          il = 1
          IF ( ibnd.EQ.0 ) THEN
            il = 0
          ELSE IF ( IBOUND(NN).LT.1 ) THEN
            il = 0
          END IF
        ELSE IF ( NUZTOP.EQ.2 ) THEN
          il = ABS(ibnd)
          IF ( il.GT.0 ) THEN
            IF ( IBOUND(NN).LT.1 ) il = 0
          ELSE
            il = 0
          END IF
        END IF
C
C6------PRINT WARNING WHEN NUZTOP IS 1 OR 2 AND ALL LAYERS ARE INACTIVE.
        IF ( il.EQ.0 ) THEN
          IF ( ibnd.NE.0 ) THEN
            IF ( NUZTOP.LT.2 ) THEN
              WRITE (IOUT, *) '***WARNING***NUZTOP IS 1 AND UPPERMOST', 
     +                        ' LAYER FOR CELL ', N, ' IS INACTIVE.'
              WRITE (IOUT, *) 'UNSATURATED FLOW WILL NOT BE ADDED TO ',
     +                        'AN ACTIVE LAYER-- SUGGEST CHANGING ',
     +                        'NUZTOP TO 3'
            ELSE
              WRITE (IOUT, *) '***WARNING***NUZTOP IS 2 AND SPECIFIED', 
     +                        ' LAYER FOR CELL ', N, ' IS INACTIVE.'
              WRITE (IOUT, *) 'UNSATURATED FLOW WILL NOT BE ADDED TO ',
     +                        'AN ACTIVE LAYER'
            END IF
          END IF
        END IF
        IF ( NUZTOP.EQ.3 .OR. NUZTOP.EQ.5 ) THEN
          ill = 1
          il = 0
          DO WHILE ( ill.LT.nlayp1 )
            node = (ill-1)*NROW*NCOL + N
            IF ( IBOUND(node).GT.0 ) THEN
              il = ill
              EXIT
            ELSE IF ( IBOUND(node).LT.0 ) THEN
              EXIT
            END IF
            ill = ill + 1
          END DO
          IF ( land.LT.0 ) land = ABS(land)
          IF ( land.EQ.0 ) land = 1
          IF ( ibnd.EQ.0 ) il = 0
          IF ( NUZTOP.EQ.5 ) THEN
            land = il
            il = abs(IUZFBND(N))
          END IF
C
C7------PRINT WARNING WHEN NUZTOP IS 3 AND ALL LAYERS ARE INACTIVE.
          IF ( ibnd.NE.0 .AND. il.EQ.0 ) THEN
            WRITE (IOUT, *) '***WARNING***NUZTOP IS 3 AND ALL LAYERS '
     +                  , ' FOR CELL ', N, ' ARE INACTIVE.'
            WRITE (IOUT, *) 
     +                 'UNSATURATED FLOW WILL NOT BE ADDED TO ANY'
     +                 , ' LAYER-- SOME WATER MAY FLOW PAST', 
     +                 ' LOWEST LAYER'
          END IF
        ELSEIF ( NUZTOP==4 ) THEN
          il = LAYNUM(N)
        END IF
        LAYNUM(N) = il
!        IF ( LAYNUM(N).EQ.0 ) LAYNUM(N) = 1   check this 5/30/2018
! Suppress seepout and ET beneath a lake
        lakflg = 0
        lakflginf = 0
        lakid = 0
        IF ( Iunitlak.GT.0 .AND. il.GT.1 ) THEN
          ir = IUZHOLD(1,il)
          ic = IUZHOLD(2, il)
          node = (il-2)*NROW*NCOL + (ir-1)*NCOL + ic
          lakid = LKARR1(node)
          IF ( lakid.GT.0 ) THEN
            lakflg = 1
            IF( STGNEW(lakid).GT.TOP(N) )
     +          lakflginf = 1
          IF ( land.LT.il ) land = il  ! moved this into check for lake cell RGN 6/14/17
          END IF
        END IF
        LANDLAYER(N) = LAND
        IF ( il.GT.0 .AND. VKS(N).GT.CLOSEZERO ) THEN
          IF ( IBOUND(NN).GT.0 ) THEN
            h = HNEW(NN)
          ELSE
            node = (NLAY-1)*NROW*NCOL + N
            h = BOT(node)
          END IF
          hld = HLDUZF(N)
          IF ( ABS(SNGL(hld)-HDRY).LT.CLOSEZERO ) hld = h
          HLDUZF(N) = h
          IF ( NUZTOP.EQ.1 ) THEN
            celtop = TOP(N) - 0.5D0*surfdep_dble
            celthick = TOP(N) - BOT(N)
          ELSE
            node = (land-2)*NROW*NCOL + N
            celtop = TOP(node) - 0.5D0*surfdep_dble
            celthick = BOT(node) - BOT(N)
          END IF
          fks = dble( VKS(N) )
          IF ( Iseepreject > 0 ) then
            fkseep = surfk(N)
          ELSE
            fkseep = fks  
          END IF
          etact = zero
C
C8------SET NWAVES TO 1 WHEN IUZFOPT IS NEGATIVE.
          IF ( IUZFOPT.GT.0 ) THEN
            thr = THTR(N)
            epsilon_sngl = EPS(N)
            epsilon = dble( epsilon_sngl )
            ths = THTS(N)
            fluxdif = ABS(dble( finfhold )-UZOLSFLX(N))
            nwaves = NWAVST(N)
          ELSE
            fluxdif = zero
            nwaves = 1
          END IF
! Suppress unsaturated ET beneath a lake
          IF ( IETFLG.GT.0 .AND. lakflginf.NE.1 ) THEN
            rootdp = ROOTDPTH(N)
            IF ( rootdp.LT.Closezero ) THEN
              rateud = zero
            ELSE
              rateud = DBLE( PETRATE(N)/rootdp )
            END IF
            wiltwc = 0.0
            IF ( IUZFOPT.GT.0 ) wiltwc = WCWILT(N)
          ELSE
            rateud = zero
            wiltwc = 0.0
            rootdp = 0.0
          END IF
          IF ( extflg == 1 ) then
            rateud = zero
            rootdp = 0.0
            wiltwc = 0.0
          END IF
          iset = 1
          iuzn = 1
          htest1 = h - celtop
          htest2 = hld - celtop
! Don't simulate infiltration and runoff for an inundated lake cell
          IF ( lakflginf.EQ.1 .AND. htest1.GT.zero ) THEN
            finfhold = 0.0
            finfact = 0.0
          END IF
          hdif = ABS(h-hld)
          IF ( htest1.GE.zero .AND. htest2.GE.zero ) THEN
! Suppress SEEPOUT beneath a lake
            IF ( lakflg.NE.1 .AND. Iseepsupress.EQ.0 ) THEN
              csepmx = dble(fkseep)*cellarea/(0.5D0*celthick)
              csep = (csepmx/surfdep_dble)*(h-celtop)
              IF ( csep .GT. csepmx ) csep = csepmx
              IF ( csep .LT. zero ) csep = zero
              SEEPOUT(N) = SNGL( (h-celtop)*csep )
              IF( SEEPOUT(N).LT.0.0 ) SEEPOUT(N) = 0.0 
            END IF
            IF ( surfdep_dble.GT.ZEROD15 ) THEN
              finfact= (finfhold/surfdep_dble)*((celtop+surfdep_dble)-h)
            END IF
            IF ( finfact.LT.0.0 ) finfact = 0.0
            IF ( finfact.GT.finfhold ) finfact = finfhold
            IF ( finfact.GT.CLOSEZERO ) THEN 
              REJ_INF(N) = cellarea * (finfhold - finfact)
            ELSE
              finfact = zero
              REJ_INF(N) = cellarea * finfhold
            END IF
            totflux = zero
            UZFLWT(N) = finfact*cellarea*DELT
            IF ( IUZFOPT.GT.0 ) THEN
              IF ( ibnd.GT.0 ) THEN             
                DELSTOR(N) = zero
                UZSTOR(N) = zero
                UZDPST(1, l) = zero
                UZTHST(1, l) = thr
              END IF
            END IF
C
C9------CALCULATE ET FROM GROUND WATER.
! Suppress ET beneath a lake
            IF ( IETFLG.GT.0 .AND. lakflginf.NE.1 ) THEN
              s = celtop
              x = DBLE( ROOTDPTH(N) )
              c = PETRATE(N)*CELLAREA
              hh = H
              call simuzet(etopt,smoothet,hh,s,x,c,trhs,thcof,dET,etgw)
              UZFETOUT(N) = 0.0
              GWET(N) = SNGL( etgw )
            END IF
            UZOLSFLX(N) = finfact
C
C10-----REMOVE ALL UNSATURATED ZONE WAVES AND CALCULATE CHANGE IN  
C         STORAGE WHEN WATER TABLE RISES TO LAND SURFACE.
          ELSE IF ( htest1.GE.zero .AND. htest2.LT.zero ) THEN
! Suppress SEEPOUT beneath a lake
            IF ( lakflg.NE.1  .AND. Iseepsupress.EQ.0 )THEN
              csepmx = fkseep*cellarea/(0.5D0*celthick)
              csep = (csepmx/surfdep_dble)*(h-celtop)
              IF ( csep .GT. csepmx ) csep = csepmx
              IF ( csep .LT. zero ) csep = zero
              SEEPOUT(N) = (h-celtop)*csep
              IF ( SEEPOUT(N).LT.zero ) SEEPOUT(N) = zero
!            ELSE
!              SEEPOUT(N) = zero
            END IF
!            IF( SEEPOUT(N).LT.zero ) SEEPOUT(N) = zero
            IF ( surfdep_dble.GT.ZEROD15 ) THEN
              finfact= (finfhold/surfdep_dble)*((celtop+surfdep_dble)-h)
            END IF
            IF ( finfact.LT.0.0 ) finfact = 0.0
            IF ( finfact.GT.finfhold ) finfact = finfhold
            IF ( finfact.GT.CLOSEZERO ) THEN 
              REJ_INF(N) = cellarea * (finfhold - finfact)
            ELSE
              finfact = 0.0
              REJ_INF(N) = cellarea * finfhold
            END IF
            IF ( IUZFOPT.GT.0 ) THEN
              IF ( ibnd.GT.0 ) THEN
                IF ( iss.EQ.0 ) THEN
                  totflux =zero
                  DELSTOR(N) = -UZSTOR(N)
                  UZSTOR(N) = zero
                  dlength = zero
                  zoldist = UZDPST(iset, l)
                  IF ( dlength.LT.zero ) dlength = zero
                  IF ( zoldist.LT.zero ) zoldist = zero
                  oldsflx = UZOLSFLX(N)
                  surflux = finfact
                  numwaves = NWAVST(N)
                  DO ik = 1, idelt
                    totflux = zero
                    etact = zero
                    fks_sngl = sngl(fks)
                    CALL UZFLOW2(l, surflux, dlength, zoldist, 
     +                         UZDPST(:,l), UZTHST(:,l), UZFLST(:,l), 
     +                         UZSPST(:,l), ITRLST(:,l), LTRLST(:,l), 
     +                         totflux, numwaves, thr, ths, fks_sngl, 
     +                         epsilon_sngl, oldsflx, iset,rateud,etact,
     +                         wiltwc, rootdp, deltinc, ic, ir, land, h,
     +                         celtop, 1, kkper)
                    totfluxtot = totfluxtot + totflux
                    totetact = totetact + etact
                    oldsflx = surflux
                    zoldist = dlength
                  END DO
                  totflux = totfluxtot
                  etact = totetact
C
C11-----RESET WAVE CHARACTERISTICS.
                  UZDPST(iset, l) = zero
                  UZTHST(iset, l) = thr
                  UZFLST(iset, l) = zero
                  UZSPST(iset, l) = zero
                  ITRLST(iset, l) = 0
                  LTRLST(iset, l) = 0
                  NWAVST(N) = 1
                  DO ii = iset + 1, (iset+NWAV/iuzn) - 1
                    UZDPST(ii, l) = zero
                    UZTHST(ii, l) = thr
                    UZFLST(ii, l) = zero
                    UZSPST(ii, l) = zero
                    ITRLST(ii, l) = 0
                    LTRLST(ii, l) = 0
                  END DO
                  UZFLWT(N) = totflux*cellarea
                ELSE
                  UZFLWT(N) = finfact*cellarea*DELT
                END IF
              ELSE
                UZFLWT(N) = finfact*cellarea*DELT
              END IF
            ELSE
              UZFLWT(N) = finfact*cellarea*DELT
            END IF
            UZOLSFLX(N) = finfact
C
C12-----CALCULATE ET DEMAND LEFT FOR GROUND WATER.
! Suppress ET beneath a lake
            IF ( IETFLG.GT.0 .AND. lakflginf.NE.1 ) THEN
              trhs = zero
              thcof = zero
              s = celtop
              x = DBLE( ROOTDPTH(N) )
              c = ( PETRATE(N)- etact/DELT )*CELLAREA
              hh = H
              IF ( c.LT.zero ) c = zero
              call simuzet(etopt,smoothet,hh,s,x,c,trhs,thcof,dET,etgw)
              UZFETOUT(N) = SNGL( etact*cellarea )
              GWET(N) = SNGL( etgw )
            END IF
C
C13-----UPDATE UNSATURATED ZONE WAVES WHEN THE WATER TABLE REMAINS
C         BELOW LAND SURFACE AND CALCULATE CHANGE IN STORAGE.         
          ELSE IF ( hdif.LT.1.0E-5 .AND. nwaves.EQ.1 .AND. 
     +              fluxdif.LT.1.0E-9 .AND. htest1.LT.2.0E-5 .AND. 
     +              IETFLG.EQ.0 ) THEN
            IF ( IUZFOPT.GT.0 ) THEN
              IF ( ibnd.GT.0 ) THEN
                IF ( iss.EQ.0 ) THEN
                  DELSTOR(N) = zero
                  zoldist = celtop - hld
                  dlength = celtop - h
                  UZDPST(1, l) = dlength
                  UZSTOR(N) = UZDPST(1, l)*(UZTHST(1, l)-thr)
     +                             *cellarea
                END IF
              END IF
            END IF
            UZFLWT(N) = finfact*cellarea*DELT
            UZOLSFLX(N) = finfact
            totflux = finfhold*DELT
            REJ_INF(N) = 0.0
          ELSE IF ( htest1.LT.zero .AND. htest2.LT.zero ) THEN
! Suppress SEEPOUT beneath a lake            
            IF ( IUZFOPT.GT.0 ) THEN
              IF ( ibnd.GT.0 ) THEN  
                IF ( iss.EQ.0 ) THEN
                  dlength = celtop - h
                  zoldist = celtop - hld
                  totflux = zero
                  IF ( dlength.LT.zero ) dlength = zero
                  IF ( zoldist.LT.zero ) zoldist = zero
                  surflux = finfhold
                  oldsflx = UZOLSFLX(N)
                  numwaves = NWAVST(N)
                  DO ik = 1, idelt
                    totflux = zero
                    etact = zero
                    fks_sngl = sngl(fks)
                    CALL UZFLOW2(l, surflux, dlength, zoldist, 
     +                         UZDPST(:,l), UZTHST(:,l), UZFLST(:,l), 
     +                         UZSPST(:,l), ITRLST(:,l), LTRLST(:,l), 
     +                         totflux, numwaves, thr, ths, fks_sngl, 
     +                         epsilon_sngl, oldsflx, iset,rateud,etact,
     +                         wiltwc, rootdp, deltinc, ic, ir, land, h,
     +                         celtop, 1, kkper)
                    totfluxtot = totfluxtot + totflux
                    totetact = totetact + etact
                    oldsflx = surflux
                    zoldist = dlength
                  END DO
                  totflux = totfluxtot
                  etact = totetact
                  loop = 1
                  ick = 0
                  NWAVST(N) = numwaves
                  IF ( loop.GT.0 ) THEN
C
C15-----CALCULATE CHANGE IN UNSATURATED ZONE STORAGE WHEN WATER TABLE
C          RISES.
                    IF ( h.GT.hld ) THEN
                      fm = zero
                      depthsave = UZDPST(iset, l)
                      jj = iset
                      jk = iset + 1
                      DO WHILE ( jk.LE.iset+NWAVST(N)-1 )
                        IF ( celtop-UZDPST(jk, l).LE.h ) jj = jk
                        jk = jk + 1
                      END DO
                      jk = iset + 1
C
C16-----WATER TABLE RISES THROUGH WAVES.                           
                      IF ( jj.GE.jk ) THEN
                        DO j = iset, iset + NWAVST(N) - 1
                          ITRLSTH(j) = ITRLST(j, l)
                        END DO
                        numwavhld = NWAVST(N)
                        NWAVST(N) = NWAVST(N) - (jj-iset)
                        UZDPST(iset, l) = depthsave - (h-hld)
                        UZTHST(iset, l) = UZTHST(jj, l)
                        UZFLST(iset, l) = UZFLST(jj, l)
                        UZSPST(iset, l) = zero
                        ITRLST(iset, l) = 0
                        LTRLST(iset, l) = 0
                        k = iset + 1
                        DO j = jj + 1, iset + numwavhld - 1
                          UZDPST(k, l) = UZDPST(j, l)
                          UZTHST(k, l) = UZTHST(j, l)
                          UZFLST(k, l) = UZFLST(j, l)
                          UZSPST(k, l) = UZSPST(j, l)
                          ITRLST(k, l) = ITRLST(j, l)
                          LTRLST(k, l) = LTRLST(j, l)
                          k = k + 1
                        END DO
C
C17-----LOOP THROUGH NUMBER OF TRAIL WAVES INTERSECTED BY WATER TABLE.                       
                        eps_m1 = EPS(N) - 1.0
                        DO j = iset, jj + 1                  
                          IF ( j.EQ.jj+1 ) THEN
                            IF ( ITRLSTH(j).GT.0 ) THEN
C18-----LEAD TRAIL WAVE BELOW WATER TABLE AND FIRST TRAIL WAVE IS 
C         ABOVE WATER TABLE.                            
                              IF ( ITRLSTH(j).EQ.1 ) THEN
                                jm1 = j - 1
                                LTRLST(jm1, l) = 1
                                ITRLST(jm1, l) = 0
                                fhold = (UZTHST(jm1, l)-thr)
     +                                  /(ths-thr)
                                IF ( fhold.LT.ZEROD15 ) fhold= zero
                                IF ( ABS(UZTHST(jm1, l)-UZTHST(j-2, l))
     +                               .LT.ZEROD15 ) THEN
                                  fhold = ((UZTHST(jm1, l)-thr)/
     +                                    (ths-thr))**epsilon
                                  IF (fhold.LT.ZEROD15) fhold= zero
                                  UZSPST(jm1, l) = (epsilon*fks/
     +                                        (ths-thr))*(fhold**eps_m1)
                                ELSE
                                  fhold = ((UZTHST(j-2, l)-thr)/
     +                                    (ths-thr))**epsilon
                                  IF (fhold.LT.ZEROD15) fhold= zero
                                  ftheta1 = fks*fhold
                                  fhold = ((UZTHST(jm1, l)-thr)/
     +                                    (ths-thr))**epsilon
                                  IF (fhold.LT.ZEROD15) fhold= zero
                                  ftheta2 = fks*fhold
                                  UZSPST(jm1, l) = (ftheta1-ftheta2)
     +                                  /(UZTHST(j-2, l)-UZTHST(jm1, l))
                                END IF
                              ELSE
C
C19-----LEAD TRAIL WAVE BELOW WATER TABLE AND MULTIPLE TRAIL WAVES 
C         ABOVE WATER TABLE.
                                DO k = iset + 1, iset + ITRLSTH(j)
                                  LTRLST(k, l) = 1
                                  ITRLST(k, l) = 0
                                  fhold = (UZTHST(k, l)-thr)/(ths-thr)
                                  IF (fhold.LT.ZEROD15) fhold= zero
                                  IF ( ABS(UZTHST(k, l)-UZTHST(k-1, l))
     +                                 .LT.ZEROD15 ) THEN
                                    fhold = ((UZTHST(k, l)-thr)/
     +                                (ths-thr))**epsilon
                                    IF ( fhold.LT.ZEROD15 )
     +                                   fhold = zero
                                    UZSPST(k, l)
     +                                  = (epsilon*fks/(ths-thr))
     +                                  *(fhold**eps_m1)
                                  ELSE
                                    fhold = ((UZTHST(k-1, l)-thr)
     +                                /(ths-thr))**epsilon
                                    IF ( fhold.LT.ZEROD15 )
     +                                   fhold = zero
                                    ftheta1 = fks*fhold
                                    fhold = ((UZTHST(k, l)-thr)/
     +                                (ths-thr))**epsilon
                                    IF ( fhold.LT.ZEROD15 )
     +                                   fhold = zero
                                    ftheta2 = fks*fhold
                                    UZSPST(k, l) = (ftheta1-ftheta2)
     +                                /(UZTHST(k-1, l)-UZTHST(k, l))
                                  END IF
                                END DO
                              END IF
                            END IF
                          ELSE IF ( j.NE.jj ) THEN
C
C20-----MULTIPLE TRAIL WAVES BELOW AND ABOVE WATER TABLE.
                            IF ( ITRLSTH(j).GT.jj-j+1 ) THEN
                              DO k = iset + 1, iset + ITRLSTH(j)
     +                          - (jj-j) - 1
                                LTRLST(k, l) = 1
                                ITRLST(k, l) = 0
                                fhold = (UZTHST(k, l)-thr)/(ths-thr)
                                IF ( fhold.LT.ZEROD15 ) fhold =zero
                                IF ( ABS(UZTHST(k, l)-UZTHST(k-1, l))
     +                               .LT.ZEROD15 ) THEN
                                  fhold = ((UZTHST(k, l)-thr)/(ths-thr))
     +                              **epsilon
                                  IF (fhold.LT.ZEROD15) fhold=zero
                                  UZSPST(k, l) = (epsilon*fks/(ths-thr))
     +                                           *(fhold**eps_m1)
                                ELSE
                                  fhold = ((UZTHST(k-1, l)-thr)/
     +                              (ths-thr))**epsilon
                                  IF (fhold.LT.ZEROD15) fhold=zero
                                  ftheta1 = fks*fhold
                                  fhold = ((UZTHST(k, l)-thr)/(ths-thr))
     +                              **epsilon
                                  IF (fhold.LT.ZEROD15) fhold=zero
                                  ftheta2 = fks*fhold
                                  UZSPST(k, l) = (ftheta1-ftheta2)
     +                              /(UZTHST(k-1, l)-UZTHST(k, l))
                                END IF
                              END DO
                            END IF
C
C21-----ONLY ONE LEAD TRAIL AND ONE TRAIL WAVE BELOW WATER TABLE
C         AND THERE ARE MUTIPLE TRAIL WAVES IN SET ABOVE WATER TABLE.
                          ELSE IF ( ITRLSTH(j).GT.1 ) THEN
                            DO k = iset + 1, iset + ITRLSTH(j) - 1
                              LTRLST(k, l) = 1
                              ITRLST(k, l) = 0
                              IF ( ABS(UZTHST(k, l)-UZTHST(k-1, l))
     +                             .LT.ZEROD15 ) THEN
                                fhold = ((UZTHST(k, l)-thr)/(ths-thr))
     +                                  **epsilon
                                IF ( fhold.LT.ZEROD15 ) fhold =zero
                                UZSPST(k, l) = (epsilon*fks/(ths-thr))
     +                                         *(fhold**eps_m1)
                              ELSE
                                fhold = ((UZTHST(k-1, l)-thr)/(ths-thr))
     +                                  **epsilon
                                IF ( fhold.LT.ZEROD15 ) fhold =zero
                                ftheta1 = fks*fhold
                                fhold = ((UZTHST(k, l)-thr)/(ths-thr))
     +                                  **epsilon
                                IF ( fhold.LT.ZEROD15 ) fhold =zero
                                ftheta2 = fks*fhold
                                UZSPST(k, l) = (ftheta1-ftheta2)
     +                            /(UZTHST(k-1, l)-UZTHST(k, l))
                              END IF
                            END DO
                          END IF
                        END DO
C
C22-----DETERMINE VOLUME OF WATER IN WAVES BELOW WATER TABLE. 
                        fm = zero
                        j = iset
                        DO WHILE ( j.LT.iset+NWAVST(N)-1 )
                          IF ( LTRLST(j, l).EQ.1 .AND. ITRLST(j+1, l)
     +                         .GT.0 ) THEN
                            k = j
                            DO WHILE ( k.LT.j+ITRLST(j+1, l) )
                              fm = fm + (UZTHST(k, l)-thr)
     +                             *(UZDPST(k, l)-UZDPST(k+1, l))
                              k = k + 1
                            END DO
                            IF ( k.EQ.iset+NWAVST(N)-1 ) THEN
                              fm = fm + (UZTHST(k, l)-thr)*UZDPST(k, l)
                            ELSE IF ( iset+NWAVST(N)-1.GT.k+1 .AND.
     +                                ITRLST(k+2, l).GT.0 .AND. 
     +                                LTRLST(k+1, l).EQ.1 ) THEN
                              fm = fm + (UZTHST(k, l)-thr)
     +                             *(UZDPST(k, l)-UZDPST(k+1, l))
                            ELSE
                              fm = fm + (UZTHST(k, l)-thr)
     +                             *(UZDPST(k, l)-UZDPST(k+1, l))
                            END IF
                            j = k
                          ELSE
                            fm = fm + (UZTHST(j, l)-thr)
     +                           *(UZDPST(j, l)-UZDPST(j+1, l))
                          END IF
                          j = j + 1
                        END DO
                        IF ( j.EQ.iset+NWAVST(N)-1 ) fm = fm + 
     +                       (UZTHST(iset+NWAVST(N)-1, l)-thr)
     +                       *UZDPST(iset+NWAVST(N), l)
C
C23-----COMPUTE VOLUME OF WATER BELOW WATER TABLE WHEN
C         NO WAVES ARE INTERSECTED.     
                      ELSE
                        UZDPST(iset, l) = celtop - h
                        fm = zero
                        j = iset
                        DO WHILE ( j.LE.iset+NWAVST(N)-2 )
                          IF ( LTRLST(j, l).EQ.1 .AND. ITRLST(j+1, l)
     +                         .GT.0 ) THEN
                            k = j
                            DO WHILE ( k.LT.j+ITRLST(j+1, l) )
                              fm = fm + (UZTHST(k, l)-thr)
     +                             *(UZDPST(k, l)-UZDPST(k+1, l))
                              k = k + 1
                            END DO
                            IF ( k.EQ.iset+NWAVST(N)-1 ) THEN
                              fm = fm + (UZTHST(k, l)-thr)*UZDPST(k, l)
                            ELSE IF ( iset+NWAVST(N)-1.GT.k+1 .AND.
     +                                ITRLST(k+2, l).GT.0 .AND. 
     +                                LTRLST(k+1, l).EQ.1 ) THEN
                              fm = fm + (UZTHST(k, l)-thr)
     +                             *(UZDPST(k, l)-UZDPST(k+1, l))
                            ELSE
                              fm = fm + (UZTHST(k, l)-thr)
     +                             *(UZDPST(k, l)-UZDPST(k+1, l))
                            END IF
                            j = k
                          ELSE
                            fm = fm + (UZTHST(j, l)-thr)
     +                          *(UZDPST(j, l)-UZDPST(j+1, l))
                          END IF
                          j = j + 1
                        END DO
                        IF ( j.EQ.iset+NWAVST(N)-1 ) fm = fm + 
     +                       (UZTHST(iset+NWAVST(N)-1, l)-thr)
     +                       *UZDPST(iset+NWAVST(N)-1, l)
                      END IF
                      IF ( fm.LT.0.0 ) fm = 0.0D0
                      uzstorhold = UZSTOR(N)
                      UZSTOR(N) = fm*cellarea
                      DELSTOR(N) = UZSTOR(N) - uzstorhold

C
C24------CALCULATE CHANGE IN UNSATURATED ZONE STORAGE WHEN WATER 
C          TABLE DECLINES.
                    ELSE IF ( h.LE.hld ) THEN
                      fm = zero
                      j = iset
                      DO WHILE ( j.LE.iset+NWAVST(N)-2 )
                        IF ( LTRLST(j, l).EQ.1 .AND. ITRLST(j+1, l)
     +                       .GT.0 ) THEN
                          k = j
                          DO WHILE ( k.LT.j+ITRLST(j+1, l) )
                            fm = fm + (UZTHST(k, l)-thr)
     +                           *(UZDPST(k, l)-UZDPST(k+1, l))
                            k = k + 1
                          END DO
                          IF ( k.EQ.iset+NWAVST(N)-1 ) THEN
                            fm = fm + (UZTHST(k, l)-thr)*UZDPST(k, l)
                          ELSE IF ( iset+NWAVST(N)-1.GT.k+1 .AND. 
     +                              ITRLST(k+2, l).GT.0 .AND. 
     +                              LTRLST(k+1, l).EQ.1 ) THEN
                            fm = fm + (UZTHST(k, l)-thr)
     +                           *(UZDPST(k, l)-UZDPST(k+1, l))
                          ELSE
                            fm = fm + (UZTHST(k, l)-thr)
     +                           *(UZDPST(k, l)-UZDPST(k+1, l))
                          END IF
                          j = k
                        ELSE
                          fm = fm + (UZTHST(j, l)-thr)
     +                         *(UZDPST(j, l)-UZDPST(j+1, l))
                        END IF
                        j = j + 1
                      END DO
                      IF ( j.EQ.iset+NWAVST(N)-1 ) fm = fm + 
     +                     (UZTHST(iset+NWAVST(N)-1, l)-thr)
     +                     *UZDPST(iset+NWAVST(N), l)
                      uzstorhold = UZSTOR(N)
                      UZSTOR(N) = fm*cellarea
                      DELSTOR(N) = UZSTOR(N) - uzstorhold
                      UZDPST(iset, l) = celtop - h
                    END IF                    
                    UZFLWT(N) = totflux*cellarea
                  ELSE
                    UZFLWT(N) = zero
                  END IF
                ELSE
                  UZFLWT(N) = finfact*cellarea*DELT
                END IF
              ELSE
                UZFLWT(N) = finfact*cellarea*DELT
              END IF
            ELSE
              UZFLWT(N) = finfact*cellarea*DELT
            END IF
C
C25-----CALCULATE ET DEMAND LEFT FOR GROUND WATER.
! Suppress ET beneath a lake
            IF ( IETFLG.GT.0 .AND. lakflginf.NE.1 ) THEN
              s = celtop
              x = ROOTDPTH(N)
              c = ( PETRATE(N)- etact/DELT )*CELLAREA
              hh = H
              IF ( c.LT.zero ) c = zero
              call simuzet(etopt,smoothet,hh,s,x,c,trhs,thcof,dET,etgw)
              UZFETOUT(N) = etact*cellarea
              GWET(N) = etgw
            END IF
            UZOLSFLX(N) = finfact
C
C26------UPDATE ALL VADOSE ZONE WAVES WHEN WATER TABLE
C          DROPS BELOW LAND SURFACE.
          ELSE IF ( htest1.LT.0.0D0 .AND. htest2.GE.0.0D0 ) THEN
            IF ( IUZFOPT.GT.0 ) THEN
              IF ( ibnd.GT.0 ) THEN
                IF ( iss.EQ.0 ) THEN
                  totflux = zero
                  DELSTOR(N) = zero
                  dlength = celtop - h
                  zoldist = zero
                  UZDPST(1, l) = zero
                  UZTHST(1, l) = thr
                  UZFLST(1, l) = zero
                  UZSPST(1, l) = zero
                  IF ( dlength.LT.zero ) dlength = zero
                  IF ( zoldist.LT.zero ) zoldist = zero
                  surflux = finfhold
                  oldsflx = zero
                  numwaves = 1
                  DO ik = 1, idelt
                    totflux = zero
                    etact = zero
                    fks_sngl = sngl(fks)
                    CALL UZFLOW2(l, surflux, dlength, zoldist, 
     +                         UZDPST(:,l), UZTHST(:,l), UZFLST(:,l), 
     +                         UZSPST(:,l), ITRLST(:,l), LTRLST(:,l), 
     +                         totflux, numwaves, thr, ths, fks_sngl, 
     +                         epsilon_sngl, oldsflx, iset,rateud,etact,
     +                         wiltwc, rootdp, deltinc, ic, ir, land, h,
     +                         celtop, 1, kkper)
                    totfluxtot = totfluxtot + totflux
                    totetact = totetact + etact
                    oldsflx = surflux
                    zoldist = dlength
                  END DO
                  totflux = totfluxtot
                  etact = totetact
                  NWAVST(N) = numwaves
                  loop = 0
                  ick = 0
                  IF ( UZTHST(iset, l).GT.thr .OR. NWAVST(N).GT.1 )
     +                 ick = 1
                  IF ( surflux.GT.zero .OR. ick.EQ.1 ) loop = 1
                  IF ( loop.GT.0 ) THEN
                    fm = zero
                    j = iset
                    DO WHILE ( j.LT.iset+NWAVST(N)-1 )
                      IF ( LTRLST(j, l).EQ.1 .AND. ITRLST(j+1, l).GT.0 )
     +                     THEN
                        k = j
                        DO WHILE ( k.LT.j+ITRLST(j+1, l) )
                          fm = fm + (UZTHST(k, l)-thr)
     +                         *(UZDPST(k, l)-UZDPST(k+1, l))
                          k = k + 1
                        END DO
                        IF ( k.EQ.iset+NWAVST(N)-1 ) THEN
                          fm = fm + (UZTHST(k, l)-thr)*UZDPST(k, l)
                        ELSE IF ( iset+NWAVST(N)-1.GT.k+1 .AND. 
     +                            ITRLST(k+2, l).GT.0 .AND. 
     +                            LTRLST(k+1, l).EQ.1 ) THEN
                          fm = fm + (UZTHST(k, l)-thr)
     +                         *(UZDPST(k, l)-UZDPST(k+1, l))
                        ELSE
                          fm = fm + (UZTHST(k, l)-thr)
     +                         *(UZDPST(k, l)-UZDPST(k+1, l))
                        END IF
                        j = k
                      ELSE
                        fm = fm + (UZTHST(j, l)-thr)
     +                       *(UZDPST(j, l)-UZDPST(j+1, l))
                      END IF
                      j = j + 1
                    END DO
                    IF ( j.EQ.iset+NWAVST(N)-1 ) fm = fm + 
     +                   (UZTHST(iset+NWAVST(N)-1, l)-thr)
     +                   *UZDPST(iset+NWAVST(N)-1, l)
                    uzstorhold = zero
                    UZSTOR(N) = fm*cellarea
                    DELSTOR(N) = UZSTOR(N) - uzstorhold
                  ELSE
                    UZSTOR(N) = zero
                  END IF
                  UZFLWT(N) = totflux*cellarea
                ELSE
                  UZFLWT(N) = finfact*cellarea*DELT
                END IF
              ELSE
                UZFLWT(N) = finfact*cellarea*DELT
              END IF
            ELSE
              UZFLWT(N) = finfact*cellarea*DELT
            END IF
            UZOLSFLX(N) = finfact
C
C27-----CALCULATE ET DEMAND LEFT FOR GROUND WATER.
C
! Suppress ET beneath a lake
            IF ( IETFLG.GT.0 .AND. lakflginf.NE.1 ) THEN
              trhs = zero
              thcof = zero
              s = celtop
              x = DBLE( ROOTDPTH(N) )
              c = ( PETRATE(N)- etact/DELT )*CELLAREA
              hh = H
              IF ( c.LT.zero ) c = zero
              call simuzet(etopt,smoothet,hh,s,x,c,trhs,thcof,dET,etgw)
              UZFETOUT(N) = etact*cellarea
              GWET(N) = etgw
            END IF
            IF ( IUZFOPT.GT.0 )THEN
              IF ( ibnd.GT.0 ) UZDPST(iset, l) = celtop - h
            END IF
          END IF
C
C28-----COMPUTE UNSATURATED ERROR FOR EACH CELL.
          volinflt = finfact*cellarea*DELT            
          IF ( iss.EQ.0 ) THEN
            volet = etact*cellarea          
            IF ( IUZFOPT.GT.0 .AND. ibnd.GT.0 ) THEN
              volflwtb = UZFLWT(N)
            ELSE
              volflwtb = volinflt
            END IF
          ELSE
            volet = zero
            volflwtb = volinflt
          END IF
          UZTOTBAL(N, 1) = UZTOTBAL(N, 1) + volinflt
          UZTOTBAL(N, 3) = UZTOTBAL(N, 3) + volflwtb
          UZTOTBAL(N, 4) = UZTOTBAL(N, 4) + volet
          UZTOTBAL(N, 7) = UZTOTBAL(N, 7) + volinflt +
     +                              Excespp(N) + rej_inf(N)
!      if(kkstp==2)then
!      error = volinflt-volflwtb-volet-DELSTOR(N)
!      write(222,333)l,ll,ic,ir,il,error,volflwtb
!      end if
!333   format(5i10,2e20.10)
          IF ( IUZFOPT.GT.0 ) THEN
            IF ( ibnd.GT.0 ) THEN
              UZTOTBAL(N, 2) = UZTOTBAL(N, 2) + DELSTOR(N)
              fminn = MAX(ABS(UZTOTBAL(N,1)), ABS(UZTOTBAL(N,2))
     +                , ABS(UZTOTBAL(N,3)))
              IF ( fminn.LE.1.0E-9 ) THEN
                prcntdif = zero
              ELSE IF ( ABS(UZTOTBAL(N,1)-UZTOTBAL(N,3))
     +                  .LT.CLOSEZERO .AND. ABS(UZTOTBAL(N,1))
     +                  .GT.CLOSEZERO ) THEN
                prcntdif = 100.0D0*UZTOTBAL(N,2)/UZTOTBAL(N,1)
              ELSE IF ( ABS(UZTOTBAL(N,1)-UZTOTBAL(N,3))
     +                  .LT.CLOSEZERO .AND. ABS(UZTOTBAL(N,1))
     +                  .GT.CLOSEZERO ) THEN
                prcntdif = 100.0D0*UZTOTBAL(N, 2)
              ELSE
                prcntdif = 100.0D0*(UZTOTBAL(N, 1)
     +                     -UZTOTBAL(N, 3)-UZTOTBAL(N, 2))
     +                     /(MAX(ABS(UZTOTBAL(N,1)), 
     +                     ABS(UZTOTBAL(N,2)), 
     +                     ABS(UZTOTBAL(N,3))))
              END IF
              UZTOTBAL(N, 5) = prcntdif
C
C29-----ACCUMULATE INFLOW AND OUTFLOW VOLUMES FROM CELLS.
              CUMUZVOL(4) = CUMUZVOL(4) + DELSTOR(N)
              UZTSRAT(4) = UZTSRAT(4) + DELSTOR(N)/DELT
              UZTSRAT(6) = UZTSRAT(6) + UZSTOR(N)/DELT
            END IF
          END IF
          CUMUZVOL(1) = CUMUZVOL(1) + volinflt
          CUMUZVOL(2) = CUMUZVOL(2) + volet
          CUMUZVOL(3) = CUMUZVOL(3) + volflwtb
          totbet = totbet + GWET(N)
          UZTSRAT(7) = UZTSRAT(7) + GWET(N)
          UZTSRAT(8) = UZTSRAT(8) + cellarea*finfsaveadd
          IF ( IETBUD.GT.0 )
     +         CUMGWET(N) = CUMGWET(N) + GWET(N)
          finfsaveadd = zero
          IF ( Isavefinf+Igsflow == 2 ) finfsaveadd = finfsave(N)
            cumapplinf = cumapplinf+cellarea*DBLE(FINF(N)) +finfsaveadd
          if ( isavefinf>0 .and. iss == 0 ) 
     +         cumapplinf = cumapplinf + cellarea*finfact
          UZTSRAT(1) = UZTSRAT(1) + volinflt/DELT
          UZTSRAT(2) = UZTSRAT(2) + volet/DELT
          UZTSRAT(3) = UZTSRAT(3) + volflwtb/DELT
 
C
C30-----NO UNSATURATED ZONE AND GROUND WATER DISCHARGES TO SURFACE.
          UZTOTBAL(N, 6) = UZTOTBAL(N, 6)
     +                            + (SEEPOUT(N))*DELT
          CUMUZVOL(5) = CUMUZVOL(5) + (SEEPOUT(N))*DELT
          UZTSRAT(5) = UZTSRAT(5) + (SEEPOUT(N))
        END IF
        ratout = ratout + ETGW
        IF ( IUZFOPT.GT.0 .AND. ibnd.GT.0 ) THEN
          IF ( iss.EQ.0 ) THEN
            ratin = ratin + UZFLWT(N)/DELT
          ELSE
            ratin = ratin + finfact*cellarea
          END IF
        ELSE !IF ( ibnd.LT.0 ) THEN    !RGN 5/11/2012
          ratin = ratin + finfact*cellarea
        END IF
        ratout2 = ratout2 + SEEPOUT(N)
C IF SOLUTE ROUTING (MT3D) IS ACTIVE THEN CALCULATE INTERCELL FLUXES
C AND WATER CONTENTS
        IF ( RTSOLUTE.GT.0 ) THEN
          IF ( ibnd.NE.0 ) THEN
            ir = IUZHOLD(1,il)
            ic = IUZHOLD(2, il)
            CALL CELL_AVERAGE( UZDPST(:,l), UZTHST(:,l), RTSOLFL(:,ll),
     +                         RTSOLWC(:,ll), RTSOLDS(:,ll), ic, ir, il,
     +                         Celtop, H, iret, finfact, thr, land, iss)
C SET UZ INTERCELL FLUX TO ZERO WHEN BELOW WATER TABLE
            IF ( IUZM.GT.0 .AND. IUZFOPT.GT.0 ) THEN
              DO K = IRET+1, NLAY
                UZFLIT(k) = zero
                UZSPIT(k) = zero
              END DO
            END IF
          END IF
        END IF
      END IF
      END DO
      !DO ir = 1, NROW
      !  DO ic = 1, NCOL
      !    IF ( LAYNUM(N).EQ.0 ) LAYNUM(N) = NLAY    check this 5/30/2018
      !  END DO
      !END DO
C
C
C31-----UPDATE RATES AND BUFFERS WITH ET FOR UZF OR MODFLOW BUDGET ITEMS.
C
C Print net recharge as ascii to a separate output file
      IF ( INETFLUX.GT.0 ) THEN
        TIMEPRINT = TIMEPRINT + SNGL(DELT)
          BUFF = 0.0
          DO N = 1, MXNDUZF
            NN = USGCELL(N)
            IF ( IUZFBND(N).NE.0 ) THEN
              dum1 = zero
              dum2 = zero
              IF ( Iunitsfr.GT.0 ) THEN
                IF ( FNETSEEP(N).GT.0.0 ) THEN
                  dum1 = DBLE(FNETSEEP(N))*DELT
                ELSE
                  dum2 = DBLE(FNETSEEP(N))*DELT
                END IF
              END IF
              IF (Iunitlak.GT.0 ) THEN
                IF ( LAKSEEP(N) .GT. 0.0 ) THEN
                  dum1 = dum1 + DBLE(LAKSEEP(N))*DELT
                ELSE
                  dum2 = dum2 + DBLE(LAKSEEP(N))*DELT
                END IF
              END IF
              FNETEXFIL1(N) = FNETEXFIL1(N)-SNGL(UZFLWT(N))
              FNETEXFIL2(N)= FNETEXFIL2(N)-SNGL(SEEPOUT(N)-GWET(N)+dum2)
              BUFF(NN) = FNETEXFIL1(N)/TIMEPRINT
           END IF          
         END DO
           txthold = netrchtext
C 
C-----SAVE NET RECHARGE RATES TO UNFORMATTED FILE FOR UZF OR MODFLOW BUDGET ITEMS.
          IF ( ICBCFL.GT.0 ) CALL UBDSV3(Kkstp, Kkper, txthold,  
     +                               UNITRECH, BUFF, LAYNUM, 1,
     +                               NCOL, NROW, NLAY, IOUT, DELT,  
     +                               PERTIM, TOTIM, IBOUND)
          txthold = netdistext
          DO ir = 1, NROW
            DO ic = 1, NCOL
              node = (ir-1)*NCOL + ic
              IF ( IUZFBND(node).NE.0 ) THEN
                BUFF(node) = FNETEXFIL2(N)/TIMEPRINT
              END IF
            END DO
          END DO
C 
C-----SAVE NET DISCHARGE RATES TO UNFORMATTED FILE FOR UZF OR MODFLOW BUDGET ITEMS.                
          IF ( ICBCFL.GT.0 ) THEN
            CALL UBDSV3(Kkstp, Kkper, txthold,  
     +                  UNITDIS, BUFF, LAYNUM, 1,
     +                  NCOL, NROW, NLAY, IOUT, DELT,  
     +                  PERTIM, TOTIM, IBOUND)
            DO ir = 1, NROW
              DO ic = 1, NCOL
                FNETEXFIL1(N) = 0.0
                FNETEXFIL2(N) = 0.0    
              END DO
            END DO
          END IF
        END IF

C
C31-----UPDATE RATES AND BUFFERS WITH ET FOR UZF OR MODFLOW BUDGET ITEMS.
C
       IF ( IETFLG.GT.0 ) THEN
         IF ( ibd.GT.0 .OR. ibduzf.GT.0 ) THEN
          BUFF = 0.0
          DO N = 1, MXNDUZF
            NN = USGCELL(N)
            IF ( IUZFBND(N).NE.0 ) THEN
              ill = LAYNUM(N)
              IF ( ill.GT.0 ) THEN
                IF ( IUZFB22.LT.0 .OR. IUZFB11.LT.0 ) THEN
                  node = (ill-1)*NROW*NCOL + N
                  IF ( IETBUD.GT.0 ) THEN
                    BUFF(node) =SNGL(-UZTOTBAL(N, 4))
                  ELSE
                    BUFF(node) = SNGL(-UZFETOUT(N)/DELT)
                  END IF
                END IF
              END IF
            END IF
          END DO
          txthold = uzettext
         END IF
       END IF
C 
C32-----SAVE ET RATES TO UNFORMATTED FILE FOR UZF OR MODFLOW BUDGET ITEMS.
      IF(IETFLG.NE.0) THEN
        IF ( IUZFB22.LT.0 .OR. IUZFB11.LT.0 ) THEN
            IF ( ibd.GT.0 ) CALL UBUDSV(Kkstp, Kkper, txthold, IUZFCB1, 
     +                                  BUFF, NCOL, NROW, NLAY, IOUT)
            IF ( ibduzf.GT.0 ) CALL UBDSV3(Kkstp, Kkper, txthold,  
     +                                 IUZFCB2, BUFF, LAYNUM, NUZTOP,
     +                                 NCOL, NROW, NLAY, IOUT, DELT,  
     +                                 PERTIM, TOTIM, IBOUND)
        END IF
      END IF
C
C33-----UPDATE RATES AND BUFFERS WITH GW ET FOR MODFLOW BUDGET ITEMS.
      IF ( IETFLG.GT.0 ) THEN
        IF ( ibd.GT.0 .OR. ibduzf.GT.0 ) THEN
          BUFF = 0.0
          DO N = 1, MXNDUZF
            NN = USGCELL(N)
            IF ( IUZFBND(N).NE.0 ) THEN
              ill = LAYNUM(N)
              IF ( ill.GT.0 ) THEN
                node = (iLl-1)*NROW*NCOL + N
                IF ( IETBUD.GT.0 ) THEN
                  BUFF(node)= SNGL(-CUMGWET(N))
                ELSE
                  BUFF(node)= SNGL(-GWET(N))
                END IF
              END IF
            END IF
          END DO
          txthold = textet
C 
C34-----SAVE GW ET RATES TO UNFORMATTED FILE FOR UZF OR MODFLOW BUDGET ITEMS.
          IF ( ibd.GT.0 ) CALL UBUDSV(Kkstp, Kkper, txthold, IUZFCB1, 
     +                                BUFF, NCOL, NROW, NLAY, IOUT)
          IF ( ibduzf.GT.0 ) CALL UBDSV3(Kkstp, Kkper, txthold,  
     +                               IUZFCB2, BUFF, LAYNUM, NUZTOP,
     +                               NCOL, NROW, NLAY, IOUT, DELT,  
     +                               PERTIM, TOTIM, IBOUND)
        END IF
      END IF
C
C35-----UPDATE RATES AND BUFFERS FOR INFILTRATION.
      IF ( ibd.GT.0 .OR. ibduzf.GT.0 .AND. IETBUD.EQ.0 ) THEN
        IF ( IUZFB22.LT.0 .OR. IUZFB11.LT.0 ) THEN
          BUFF = 0.0
          DO N = 1, MXNDUZF
            NN = USGCELL(N)
            IF ( IUZFBND(N).NE.0 ) THEN
              ill = LAYNUM(N)
              node = (ill-1)*NROW*NCOL + N
              IF ( ill.GT.0 ) THEN
                IF ( IUZFB22.LT.0 .OR. IUZFB11.LT.0 ) THEN
                  BUFF(node)= SNGL( UZOLSFLX(N)*AREA(N) )
                 END IF
              END IF
            END IF
          END DO
        END IF
C   
C37-----SAVE INFILTRATION RATES TO UNFORMATTED FILE.
        IF ( IUZFB22.LT.0 .OR. IUZFB11.LT.0 ) THEN
          IF ( ibd.GT.0 ) CALL UBUDSV(Kkstp, Kkper, textinf, IUZFCB1,
     +                                BUFF, NCOL, NROW, NLAY, IOUT)
          IF ( ibduzf.GT.0 ) CALL UBDSV3(Kkstp, Kkper, textinf,  
     +                                   IUZFCB2, BUFF, LAYNUM, NUZTOP,
     +                                   NCOL, NROW, NLAY, IOUT, DELT,  
     +                                   PERTIM, TOTIM, IBOUND)
        END IF
      END IF

C--not sure if this is used for MODSIM-MODFLOW. Uncomment if yes.
C35-----UPDATE RATES AND BUFFERS FOR SFR-DIVERTED INFILTRATION.
!      IF ( Iunitsfr.GT.0 ) THEN
!        IF ( IUZFB22.LT.0 .OR. IUZFB11.LT.0 ) THEN
!          IF ( ibd.GT.0 .OR. ibduzf.GT.0 ) THEN                                              
!            BUFF = 0.0
!            DO ir = 1, NROW                                                                  
!              DO ic = 1, NCOL                                                                
!                ill = LAYNUM(N)                                                         
!                IF ( ill.GT.0 ) THEN                                                         
!                  BUFF(ic, ir, ill)= FINF(ic, ir)*DELC(ir)*DELR(ic)+
!     +                               EXCESPP(ic,ir)-RECHSAVE(ic,ir)*
!     +                               DELC(ir)*DELR(ic)
!                  IF ( BUFF(ic, ir, ill).LT.0.0 ) 
!     +            BUFF(ic, ir, ill) = 0.0
!                END IF
!              END DO
!            END DO
!          END IF
C   
C37-----SAVE INFILTRATION RATES TO UNFORMATTED FILE.
!          IF ( ibd.GT.0 ) CALL UBUDSV(Kkstp, Kkper, textinf2, IUZFCB1,
!     +                                BUFF, NCOL, NROW, NLAY, IOUT)
!          IF ( ibduzf.GT.0 ) CALL UBDSV3(Kkstp, Kkper, textinf2,  
!     +                                   IUZFCB2, BUFF, LAYNUM, NUZTOP,
!     +                                   NCOL, NROW, NLAY, IOUT, DELT,  
!     +                                   PERTIM, TOTIM, IBOUND)
!        END IF
!      END IF
C--possible end here for MODSIM-MODFLOW
C
C--Uncomment for MODSIM-MODFLOW required output. 
C35-----UPDATE RATES AND BUFFERS FOR INFILTRATION.
!      IF ( ibd.GT.0 .OR. ibduzf.GT.0 .AND. IETBUD.EQ.0 ) THEN
!        IF ( IUZFB22.LT.0 .OR. IUZFB11.LT.0 ) THEN
!          CALL INITARRAY(TOTCELLS,0.0,BUFF(:,:,1))
!          DO ir = 1, NROW
!            DO ic = 1, NCOL
!             DO il = 1, NLAY
!               BUFF(ic, ir, il) = 0.0
!             END DO
!              IF ( IUZFBND(ic,ir).NE.0 ) THEN
!                ill = LAYNUM(ic, ir)
!                IF ( ill.GT.0 ) THEN
!                  IF ( IUZFB22.LT.0 .OR. IUZFB11.LT.0 ) THEN
!                    BUFF(ic, ir, ill)= RECHSAVE(N)* !EDM 4/3/15 [print just precip (specified in UZF7 input file) for MS/MF]
!     +                                 DELC(ir)*DELR(ic)
!                  END IF
!                ELSE
!                  LAYNUM(N) = NLAY
!                END IF
!              ELSE
!                LAYNUM(N) = NLAY
!              END IF
!            END DO
!          END DO
!        END IF
C   
C37-----SAVE INFILTRATION RATES TO UNFORMATTED FILE.
!        IF ( IUZFB22.LT.0 .OR. IUZFB11.LT.0 ) THEN
!          IF ( ibd.GT.0 ) CALL UBUDSV(Kkstp, Kkper, textinf, IUZFCB1,
!     +                                BUFF, NCOL, NROW, NLAY, IOUT)
!          IF ( ibduzf.GT.0 ) CALL UBDSV3(Kkstp, Kkper, textinf,  
!     +                                   IUZFCB2, BUFF, LAYNUM, NUZTOP,
!     +                                   NCOL, NROW, NLAY, IOUT, DELT,  
!     +                                   PERTIM, TOTIM, IBOUND)
!        END IF
!      END IF
C--Uncomment to here for MODSIM-MODFLOW
C38-----UPDATE RATES AND BUFFERS FOR RECHARGE.
      IF ( ibd.GT.0 .OR. ibduzf.GT.0 .AND. IETBUD.EQ.0 ) THEN
        BUFF = 0.0
        DO N = 1, MXNDUZF
          NN = USGCELL(N)
          IF ( IUZFBND(N).NE.0 ) THEN
            ill = LAYNUM(N)
            node = (ill-1)*NROW*NCOL + N
            IF ( IUZFOPT.GT.0 .AND. IUZFBND(N).NE.0 ) THEN
              IF ( ill.GT.0 ) THEN
                BUFF(node) = SNGL( UZFLWT(N)/DELT )
              END IF
            ELSE
              IF ( ill.GT.0 ) THEN
                BUFF(node) = SNGL( UZOLSFLX(N)*AREA(N) )
              END IF
             END IF
          END IF
        END DO
      END IF
C
C39-----SAVE ACTUAL INFILTRATION RATES TO UNFORMATTED FILE.
      IF ( IETBUD.EQ.0 ) THEN
        IF ( ibd.GT.0 ) CALL UBUDSV(Kkstp, Kkper, textrch, IUZFCB1, 
     +                            BUFF, NCOL, NROW, NLAY, IOUT)
        IF ( ibduzf.GT.0 ) CALL UBDSV3(Kkstp, Kkper, textrch,  
     +                               IUZFCB2, BUFF, LAYNUM, NUZTOP,
     +                               NCOL, NROW, NLAY, IOUT, DELT,  
     +                               PERTIM, TOTIM, IBOUND)
      END IF
C
C40-----UPDATE RATES AND BUFFERS FOR SURFACE LEAKAGE RATES.
      IF ( ibd.GT.0 .OR. ibduzf.GT.0 .AND. IETBUD.EQ.0 ) THEN
        BUFF = 0.0
        DO N = 1, MXNDUZF
          NN = USGCELL(N)
          IF ( IUZFBND(N).NE.0 ) THEN
            ill = LAYNUM(N)
            IF ( ill.GT.0 ) THEN
              node = (ill-1)*NROW*NCOL + N
              BUFF(node) = SNGL(-SEEPOUT(node))
            END IF
          END IF
        END DO
      END IF
C41-----SAVE SURFACE LEAKAGE TO UNFORMATTED FILE.
      IF ( IETBUD.EQ.0 ) THEN
        IF ( ibd.GT.0 ) CALL UBUDSV(Kkstp, Kkper, textexfl, IUZFCB1, 
     +                            BUFF, NCOL, NROW, NLAY, IOUT)
        IF ( ibduzf.GT.0 ) CALL UBDSV3(Kkstp, Kkper, textexfl,  
     +                               IUZFCB2, BUFF, LAYNUM, NUZTOP,
     +                               NCOL, NROW, NLAY, IOUT, DELT,  
     +                               PERTIM, TOTIM, IBOUND)
      END IF
C
C40-----UPDATE RATES AND BUFFERS FOR REJECTED INFILTRATON RATES.
      IF ( ibd.GT.0 .OR. ibduzf.GT.0 .AND. IETBUD.EQ.0 ) THEN
        BUFF = 0.0
        DO N = 1, MXNDUZF
          NN = USGCELL(N)
          IF ( IUZFBND(N).NE.0 ) THEN
            ill = LAYNUM(N)
            IF ( ill.GT.0 ) THEN
              node = (ill-1)*NROW*NCOL + N
              BUFF(node) = EXCESPP(N) + REJ_INF(N)
            END IF
          END IF
        END DO
      END IF
C41-----SAVE REJECTED INFILTRATON RATES TO UNFORMATTED FILE.
      IF ( IUZFB22.LT.0 .OR. IUZFB11.LT.0 ) THEN
        IF ( ibd.GT.0 ) CALL UBUDSV(Kkstp, Kkper, textrej, IUZFCB1, 
     +                            BUFF, NCOL, NROW, NLAY, IOUT)
        IF ( ibduzf.GT.0 ) CALL UBDSV3(Kkstp, Kkper, textrej,  
     +                               IUZFCB2, BUFF, LAYNUM, NUZTOP,
     +                               NCOL, NROW, NLAY, IOUT, DELT,  
     +                               PERTIM, TOTIM, IBOUND)
      END IF
C
C40-----UPDATE RATES AND BUFFERS FOR STORAGE CHANGES.
      IF ( ibd.GT.0 .OR. ibduzf.GT.0 ) THEN
          BUFF = 0.0
          IF ( IUZFOPT.EQ.1 .OR. IUZFOPT.EQ.2 ) THEN
          DO N = 1, MXNDUZF
            NN = USGCELL(N)
            IF ( IUZFBND(N).NE.0 ) THEN
              ill = LAYNUM(N)
              IF ( ill.GT.0 ) THEN
                node = (ill-1)*NROW*NCOL + N
                IF ( ill.GT.0 ) THEN
                  BUFF(node) = SNGL( DELSTOR(N)/delt )
                END IF
              END IF
            END IF
          END DO
        END IF
      END IF
C41-----UPDATE RATES AND BUFFERS FOR STORAGE CHANGES.
      IF ( IUZFB22.LT.0 .OR. IUZFB11.LT.0 ) THEN
        IF ( ibd.GT.0 ) CALL UBUDSV(Kkstp, Kkper, uzsttext, IUZFCB1, 
     +                            BUFF, NCOL, NROW, NLAY, IOUT)
        IF ( ibduzf.GT.0 ) CALL UBDSV3(Kkstp, Kkper, uzsttext,  
     +                               IUZFCB2, BUFF, LAYNUM, NUZTOP,
     +                               NCOL, NROW, NLAY, IOUT, DELT,  
     +                               PERTIM, TOTIM, IBOUND)
      END IF
C
C42-----PRINT RESULTS.
      bigvl1 = 9.99999d11
      bigvl2 = 9.99999d10
      small = 0.1D0
C
C43------MOVE TOTAL RECHARGE RATE INTO VBVL FOR PRINTING BY BAS6OT.
      VBVL(4, MSUM) = zero
      VBVL(3, MSUM) = ratin
C
C44------ADD RECHARGE FOR TIME STEP TO RECHARGE ACCUMULATOR IN VBVL.
      VBVL(2, MSUM) = VBVL(2, MSUM) + ratout*DELT
      VBVL(1, MSUM) = VBVL(1, MSUM) + ratin*DELT
C
C45-----MOVE BUDGET TERM LABELS TO VBNM FOR PRINT BY MODULE BAS6OT.
      VBNM(MSUM) = textrch
C
C46-----INCREMENT BUDGET TERM COUNTER.
      MSUM = MSUM + 1
C
C47------MOVE TOTAL ET RATE INTO VBVL FOR PRINTING BY BAS6OT.
      ratin = zero
      VBVL(4, MSUM) = ratout
      VBVL(3, MSUM) = ratin
C
C48------ADD ET FOR TIME STEP TO RECHARGE ACCUMULATOR IN VBVL.
      VBVL(2, MSUM) = VBVL(2, MSUM) + ratout*DELT
      VBVL(1, MSUM) = VBVL(1, MSUM) + ratin*DELT
C
C49-----MOVE BUDGET TERM LABELS TO VBNM FOR PRINT BY MODULE BAS6OT.
      VBNM(MSUM) = textet
C
C50-----INCREMENT BUDGET TERM COUNTER.
      MSUM = MSUM + 1
C
C51------MOVE TOTAL SURFACE LEAKAGE RATE INTO VBVL FOR PRINTING 
C          BY BAS6OT.
      VBVL(4, MSUM) = ratout2
      VBVL(3, MSUM) = zero
C
C52------ADD SURFACE LEAKAGE FOR TIME STEP TO RECHARGE ACCUMULATOR 
C          IN VBVL.
      VBVL(2, MSUM) = VBVL(2, MSUM) + ratout2*DELT
      VBVL(1, MSUM) = VBVL(1, MSUM) + ratin*DELT
C
C53-----MOVE BUDGET TERM LABELS TO VBNM FOR PRINT BY MODULE BAS6OT.
      VBNM(MSUM) = textexfl
C
C54-----INCREMENT BUDGET TERM COUNTER.
      MSUM = MSUM + 1
C
C55-----UNSATURATED ZONE INFORMATION TO SEPARATE FILE WHEN REQUESTED
C        (IUZFCB2>0).
      prcntercum = 0.0
      prcnterrat = 0.0
      IF ( IUZFOPT.GT.0 ) THEN
        IF ( IBUDFL.GT.0 ) THEN
C
C56-----WRITE BUDGET INFORMATION FOR UNSATURATED ZONE TO MAIN LIST FILE.
          WRITE (IOUT, 9002) Kkstp, Kkper
          WRITE (IOUT, 9003)
C
C57-----PRINT INFLOW AND OUTFLOW VOLUMES AND RATES.
          IF ( ABS(CUMUZVOL(1)).LT.NEARZERO .AND. 
     +         (ABS(CUMUZVOL(1)).GE.bigvl1 .OR. ABS(CUMUZVOL(1))
     +         .LT.small) ) THEN
            WRITE (val1, '(1PE17.4)') CUMUZVOL(1)
          ELSE
            WRITE (val1, '(F17.4)') CUMUZVOL(1)
          END IF
          IF ( ABS(UZTSRAT(1)).LT.NEARZERO .AND. 
     +         (ABS(UZTSRAT(1)).GE.bigvl1 .OR. ABS(UZTSRAT(1)).LT.small)
     +         ) THEN
            WRITE (val2, '(1PE17.4)') UZTSRAT(1)
          ELSE
            WRITE (val2, '(F17.4)') UZTSRAT(1)
          END IF
          WRITE (IOUT, 9004) uzinftxt, val1, uzinftxt, val2
          WRITE (IOUT, 9005)
          IF ( ABS(CUMUZVOL(2)).LT.NEARZERO .AND. 
     +         (ABS(CUMUZVOL(2)).GE.bigvl1 .OR. ABS(CUMUZVOL(2))
     +         .LT.small) ) THEN
            WRITE (val1, '(1PE17.4)') CUMUZVOL(2)
          ELSE
            WRITE (val1, '(F17.4)') CUMUZVOL(2)
          END IF
          IF ( ABS(UZTSRAT(2)).LT.NEARZERO .AND. 
     +         (ABS(UZTSRAT(2)).GE.bigvl1 .OR. ABS(UZTSRAT(2)).LT.small)
     +         ) THEN
            WRITE (val2, '(1PE17.4)') UZTSRAT(2)
          ELSE
            WRITE (val2, '(F17.4)') UZTSRAT(2)
          END IF
          WRITE (IOUT, 9004) uzettext, val1, uzettext, val2
          IF ( ABS(CUMUZVOL(3)).LT.NEARZERO .AND. 
     +         (ABS(CUMUZVOL(3)).GE.bigvl1 .OR. ABS(CUMUZVOL(3))
     +         .LT.small) ) THEN
            WRITE (val1, '(1PE17.4)') CUMUZVOL(3)
          ELSE
            WRITE (val1, '(F17.4)') CUMUZVOL(3)
          END IF
          IF ( ABS(UZTSRAT(3)).LT.NEARZERO .AND. 
     +         (ABS(UZTSRAT(3)).GE.bigvl1 .OR. ABS(UZTSRAT(3)).LT.small)
     +         ) THEN
            WRITE (val2, '(1PE17.4)') UZTSRAT(3)
          ELSE
            WRITE (val2, '(F17.4)') UZTSRAT(3)
          END IF
          WRITE (IOUT, 9004) textrch, val1, textrch, val2
C
C58----CALCULATE DIFFERENCE AND ERROR BETWEEN INFLOW AND OUTFLOW.
          IF ( CUMUZVOL(4).GT.0.0 ) THEN
            totvin = CUMUZVOL(1)
            totvot = CUMUZVOL(2) + CUMUZVOL(3) + CUMUZVOL(4)
          ELSE
            totvin = CUMUZVOL(1) - CUMUZVOL(4)
            totvot = CUMUZVOL(2) + CUMUZVOL(3)
          END IF
          IF ( UZTSRAT(4).GT.0.0 ) THEN
            totrin = UZTSRAT(1)
            totrot = UZTSRAT(2) + UZTSRAT(3) + UZTSRAT(4)
          ELSE
            totrin = UZTSRAT(1) - UZTSRAT(4)
            totrot = UZTSRAT(2) + UZTSRAT(3)
          END IF
          IF ( ABS(totrin+totrot).GT.CLOSEZERO ) THEN
            fmax = totrin
            IF ( fmax.LT.totrot ) fmax = totrot
            prcnterrat = 100.*(totrin-totrot)/(fmax)
          ELSE
            prcnterrat = 0.0
          END IF
          IF ( ABS(totvin+totvot).GT.CLOSEZERO ) THEN
            prcntercum = 100.*(totvin-totvot)/(totvin+totvot)/2.0
          ELSE
            prcntercum = 0.0
          END IF
          cumdiff = CUMUZVOL(1) - (CUMUZVOL(2)+CUMUZVOL(3))
          ratedif = UZTSRAT(1) - (UZTSRAT(2)+UZTSRAT(3))
          acumdif = ABS(cumdiff)
          aratdif = ABS(ratedif)
!          IF ( acumdif.LT.NEARZERO .AND. 
!     +         (acumdif.GE.bigvl2 .OR. acumdif.LT.small) ) THEN
          IF ( acumdif>bigvl2 .OR. acumdif<small ) THEN
            WRITE (val1, '(1PE17.4)') cumdiff
          ELSE
            WRITE (val1, '(F17.4)') cumdiff
          END IF
!          IF ( aratdif.LT.NEARZERO .AND. 
!     +         (aratdif.GE.bigvl2 .OR. aratdif.LT.small) ) THEN
          IF ( aratdif>bigvl2 .OR. aratdif<small) THEN
            WRITE (val2, '(1PE17.4)') ratedif
          ELSE
            WRITE (val2, '(F17.4)') ratedif
          END IF
          WRITE (IOUT, 9006) val1, val2
          WRITE (IOUT, 9007)
          unsatvol = ABS(CUMUZVOL(4))
          unsatrat = ABS(UZTSRAT(4))
!          IF ( unsatvol.LT.NEARZERO .AND. 
!     +         (unsatvol.GE.bigvl1 .OR. unsatvol.LT.small) ) THEN
          IF ( unsatvol>bigvl2 .OR. unsatvol<small ) THEN
            WRITE (val1, '(1PE17.4)') CUMUZVOL(4)
          ELSE
            WRITE (val1, '(F17.4)') CUMUZVOL(4)
          END IF
!          IF ( unsatrat.LT.NEARZERO .AND. 
!     +         (unsatrat.GE.bigvl1 .OR. unsatrat.LT.small) ) THEN
          IF ( unsatrat>bigvl2 .OR. unsatrat<small ) THEN
            WRITE (val2, '(1PE17.4)') UZTSRAT(4)
          ELSE
            WRITE (val2, '(F17.4)') UZTSRAT(4)
          END IF
          WRITE (IOUT, 9004) uzsttext, val1, uzsttext, val2
          WRITE (IOUT, 9008)
          WRITE (IOUT, 9009) prcntercum, prcnterrat
        END IF
cdep changed conditional end if location 7/30/08
      END IF

C
C59----PRINT TIME SERIES OF UZ FLOW AND STORAGE OR MOISTURE CONTENT
C        PROFILES FOR SELECTED CELLS.      
      IF ( NUZGAG.GT.0 ) THEN
C
C60----LOOP OVER GAGING STATIONS.
        iog = 1
        DO WHILE ( iog.LE.NUZGAG )
          iuzrow = IUZLIST(1, iog)
          iuzcol = IUZLIST(2, iog)
          iftunit =IUZLIST(3, iog)
          iuzopt = IUZLIST(4, iog)
          N = (iuzrow-1)*NCOL + iuzcol
          IF ( iuzopt .LT. 4 ) THEN
            il = LAYNUM(N)
          ELSE
            il = 0
          END IF
          IF ( il.GT.0 ) THEN
            land = LANDLAYER(N)
            IF ( land.GT.0 ) THEN
              node2 = (il-1)*NROW*NCOL + (iuzrow-1)*NCOL + iuzcol
              ghnw = sngl( HNEW(node2) )
              node3 = (land-1)*NROW*NCOL + (iuzrow-1)*NCOL + iuzcol
              celtop = TOP(node3) - 0.5D0 * surfdep_dble
              ghdif = sngl( celtop ) - ghnw
              gcumapl = sngl( UZTOTBAL(N, 7) )
              gcumin = sngl( UZTOTBAL(N, 1) )
              gcumrch = sngl( UZTOTBAL(N, 3) )
              gdelstor = sngl( UZTOTBAL(N, 2) )
              ginfltr = sngl( UZOLSFLX(N)*AREA(node) )
              gaplinfltr = FINF(N)
!              if ( Iunitswr > 0 ) then
!                if ( NUMIRRWEL > 0 )  
!                     gaplinfltr = gaplinfltr + 
!                     WELLIRRUZF(N)
!              end if
!              if ( Iunitsfr > 0 .AND. IunitsWr > 0 ) then
!                if ( NUMIRRDIVERSION > 0 ) gaplinfltr = 
!     +                                gaplinfltr +
!     +                                DIVERSIONIRRUZF(N)
!                end if
                gaplinfltr = gaplinfltr*AREA(N)
                IF ( IUZFOPT.GT.0 ) THEN
                  guzstore = sngl( UZSTOR(N) )
                  grchr = sngl( UZFLWT(N)/DELT )
                  gdlstr = sngl( DELSTOR(N)/DELT )
                  gseep = sngl( UZTOTBAL(N, 6) )
                  gseepr = sngl( SEEPOUT(N) )
                END IF
              END IF
            END IF
            IF ( iftunit.GT.0 ) THEN
C
C61-----GET OUTTYPE FOR SPECIFIED UNSATURATED ZONE CELL.
              SELECT CASE (iuzopt)
C
C62-----CASE 1: WRITE VOLUMES IN, OUT, AND IN STORAGE FOR A CELL.
              CASE (1)
              WRITE (iftunit, 9011) il, TOTIM, ghnw, ghdif, gcumapl, 
     +                     gcumin, gcumrch, guzstore, gdelstor, gseep
C
C63-----CASE 2: WRITE VOLUMES AND RATES FOR CELL.
              CASE (2)
                WRITE (iftunit, 9012) il, TOTIM, ghnw, ghdif, gcumapl,
     +                                gcumin, gcumrch, guzstore, 
     +                                gdelstor, gseep, gaplinfltr, 
     +                                ginfltr, grchr, gdlstr, gseepr
C
C64-----CASE 3: WRITE UNSATURATED-ZONE MOISTURE PROFILES.
              CASE (3)
C
C65-----TOTAL WATER CONTENT OVER SPECIFIED DEPTH.
                IF ( IUZFOPT.GT.0) THEN
                  IF ( iftunit.NE.0 ) THEN
                    igflg = 1
                    l = 0
                    ll = 1
                    DO WHILE ( ll.LE.NCOL*NROW .AND. igflg.EQ.1 )
                      nuzr = IUZHOLD(1, ll)
                      nuzc = IUZHOLD(2, ll)
                      node = (nuzr-1)*NCOL + nuzc
                      IF ( IUZFBND(node).GT.0 ) l = l + 1
                      IF ( nuzr.EQ.iuzrow .AND. nuzc.EQ.iuzcol .AND. 
     +                    ghdif.GT.0.0 ) THEN
                        thr = THTR(N)
                        depthinc = ghdif/40.001D0
                        depthsave = depthinc
                        totalwc = 0.0
                        igflg = 0
                        kknt = 0
                        PROFILE: DO WHILE (depthsave-ghdif.LT.CLOSEZERO)
                          IF ( depthsave.LT.CLOSEZERO )EXIT PROFILE
                          kknt = kknt + 1
                          iset = 1
                          fm = 0.0D0
                          jj = iset
                          jk = iset + NWAVST(N) - 1
                          nwavm1 = jk
                          DO WHILE ( jk.GE.iset )
                            IF ( UZDPST(jk, l).LT.depthsave ) jj = jk
                            jk = jk - 1
                          END DO
                          IF ( jj.GT.iset ) THEN
                            fm = fm + (UZTHST(jj-1, l)-thr)
     +                           *(depthsave-UZDPST(jj, l))
                            DO j = jj, nwavm1 - 1
                              fm = fm + (UZTHST(j, l)-thr)
     +                             *(UZDPST(j, l)-UZDPST(j+1, l))
                            END DO
                            fm = fm + (UZTHST(nwavm1, l)-thr)
     +                           *UZDPST(nwavm1, l)
                          ELSE
                            fm = fm + (UZTHST(nwavm1, l)-thr)*depthsave
                          END IF
                          avdpt = depthsave
                          IF ( avdpt.GE.ghdif-depthinc ) THEN
                            avwat = UZTHST(1, l)
                            avdpt = ghdif
                          ELSE
                            avwat = thr+(fm-totalwc)/depthinc
                          END IF
                          totalwc = fm
                          depthsave = depthsave + depthinc
                          IF ( kknt.EQ.1 ) THEN
                            WRITE ( iftunit, 9013 ) il, TOTIM, ghnw, 
     +                             ghdif, avdpt, avwat
                          ELSE
                            WRITE (iftunit, 9014) avdpt, avwat
                          END IF
                        END DO PROFILE
                      END IF
                      ll = ll + 1
                    END DO
                  END IF
                END IF
C
C66-----CASE 4: WRITE TOTAL INFILTRATION, RUNOFF, ET AND RATES FOR
C                 ALL ACTIVE CELLS.
                  CASE (4)
                  WRITE (iftunit, 9016) TOTIM, cumapplinf, TOTRUNOFF, 
     1                   UZTSRAT(1), UZTSRAT(5), UZTSRAT(2), totbet, 
     2                   UZTSRAT(4), UZTSRAT(3)                 
                END SELECT
              END IF
            iog = iog + 1
          END DO
        END IF
C
      IF ( IBUDFL.GT.0 ) WRITE (IOUT, 9015)
C67-----FORMATS.
 9002 FORMAT (1X//,'UNSATURATED ZONE PACKAGE VOLUMETRIC BUDGET FOR ', 
     +        ' TIME STEP', I0, ' STRESS PERIOD ', I0, /2X, 78('-')//) !gsf
 9003 FORMAT (1X, /5X, 'CUMULATIVE VOLUMES', 6X, 'L**3', 7X, 
     +        'RATES FOR THIS TIME STEP', 6X, 'L**3/T'/5X, 18('-'), 17X,
     +        24('-')//11X, 'IN:', 38X, 'IN:'/11X, '---', 38X, '---')
 9004 FORMAT (1X, 3X, A16, ' =', A17, 6X, A16, ' =', A17)
 9005 FORMAT (1X, /10X, 'OUT:', 37X, 'OUT:'/10X, 4('-'), 37X, 4('-'))
 9006 FORMAT (1X, /12X, 'IN - OUT =', A, 14X, 'IN - OUT =', A)
 9007 FORMAT (1X, /10X, 'STORAGE:', 33X, 'STORAGE:'/10X, 8('-'), 33X, 
     +        8('-'))
 9008 FORMAT (1X, /1X, 
     +        'PERCENT DISCREPANCY IS DIFFERENCE BETWEEN IN-OUT', 
     +        ' MINUS CHANGE IN STORAGE', 1X, /1X, 
     +        'DIVIDED BY THE AVERAGE OF IN', ' AND OUT TIMES 100')
 9009 FORMAT (1X, /1X, 'PERCENT DISCREPANCY =', F15.2, 5X, 
     +        'PERCENT DISCREPANCY =', F15.2, ///)
 9011 FORMAT (9X, I5, 3X, 9(1PE14.7, 1X))
 9012 FORMAT (9X, I5, 3X, 14(1PE14.7, 1X))
 9013 FORMAT (9X, I5, 3X, 5(1PE14.7, 1X))
 9014 FORMAT (62X, 2(1PE14.7, 1X))
 9015 FORMAT (//)
 9016 FORMAT (9X, 1PE14.7, 1X, 9(2X,1PE14.7))
C
      RETURN
      END SUBROUTINE GWF2UZF7BDu1
C
C-------SUBROUTINE UZFLOW2
      SUBROUTINE UZFLOW2(I, Surflux, Dlength, Zoldist, Depth, Theta, 
     +                   Flux, Speed, Itrwave, Ltrail, Totalflux, 
     +                   Numwaves, Thetar, Thetas, Fksat, Eps, Oldsflx, 
     +                   Jpnt, Rateud, Etout, Wiltwc, Rootdepth, Delt,
     +                   node, land, h, celtop, mtflg, kper)
C     ******************************************************************
C     COMPUTE WAVE INTERACTION WITHIN AN UNSATURATED FLOW CELL
!--------REVISED FOR MODFLOW-2005 RELEASE 1.9, FEBRUARY 6, 2012
C     VERSION 1.0.5:  April 5, 2012
C     VERSION 1.0.5:  April 5, 2012
C     ******************************************************************
      USE GWFUZFMODULE, ONLY: NWAV, THETAB, FLUXB, IETFLG, NEARZERO,
     +                        ZEROD6, ZEROD7, ZEROD9
      USE GLOBAL,       ONLY: ITMUNI, LENUNI, IOUT, NCOL
      IMPLICIT NONE
C     ------------------------------------------------------------------
C     SPECIFICATIONS:
C     ------------------------------------------------------------------
C     ARGUMENTS
C     ------------------------------------------------------------------
      INTEGER I, Jpnt, Numwaves, Itrwave(NWAV), Ltrail(NWAV), land, kper
      REAL Eps, Fksat, Rootdepth, Thetas, Wiltwc
      INTEGER mtflg, node
      DOUBLE PRECISION Depth(NWAV), Theta(NWAV), Flux(NWAV), Speed(NWAV)
      DOUBLE PRECISION Dlength, Zoldist, Totalflux, Surflux, Oldsflx, 
     +                 Rateud, Etout, Thetar, Delt, h, celtop
C     ------------------------------------------------------------------
C     LOCAL VARIABLES
C     ------------------------------------------------------------------
      DOUBLE PRECISION ffcheck, feps2, feps, time, fm, dlength2, 
     +                 factor1, factor2
      DOUBLE PRECISION thetadif
      INTEGER itester, j, jj, jm1, itrailflg, numwavesd
      INTEGER jpntp1, jpntm1
C     ------------------------------------------------------------------
      jpntp1 = Jpnt + 1
      jpntm1 = Jpnt - 1
      time = 0.0D0
      Totalflux = 0.0D0
      factor1 = 1.0D0
      factor2 = 1.0D0
      feps = ZEROD9
      feps2 = ZEROD9
      IF ( ITMUNI.EQ.1 ) THEN
        factor1 = 1.0D0/86400.0D0
      ELSE IF ( ITMUNI.EQ.2 ) THEN
        factor1 = 1.0D0/1440.0D0
      ELSE IF ( ITMUNI.EQ.3 ) THEN
        factor1 = 1.0D0/24.0D0 
      ELSE IF ( ITMUNI.EQ.5 ) THEN
        factor1 = 365.0D0
      END IF    
      IF ( LENUNI.EQ.1 ) THEN
        factor2 = 1.0D0/0.3048
      ELSE IF ( LENUNI.EQ.3 ) THEN
        factor2 = 100.0D0
      END IF 
      feps = feps*factor1*factor2
      feps2 = feps2*factor1*factor2
      Etout = 0.0D0
      itrailflg = 0
      fm = 0.0D0
      Oldsflx = Flux(jpntm1+Numwaves)
C1------DETERMINE IF WATER TABLE IS RISING OR FALLING.
      IF ( (Dlength-Zoldist).LT.-feps ) THEN
        dlength2 = Dlength
        Dlength = Zoldist
      ELSE IF ( (Dlength-Zoldist).GT.feps ) THEN
        dlength2 = Zoldist + 1.0D0
        thetadif = ABS(Theta(Jpnt)-Thetar)
        IF ( thetadif.GT.ZEROD6 ) THEN
          DO j = Jpnt + Numwaves, jpntp1, -1
            jm1 = j - 1
            Theta(j) = Theta(jm1)
            Flux(j) = Flux(jm1)
            Speed(j) = Speed(jm1)
            Depth(j) = Depth(jm1)
            Itrwave(j) = Itrwave(jm1)
            Ltrail(j) = Ltrail(jm1)
          END DO
          IF ( Theta(jpntp1).GT.Thetar ) THEN
            Speed(jpntp1) = Flux(jpntp1)/(Theta(jpntp1)-Thetar)
          ELSE
            Speed(jpntp1) = 0.0D0
          END IF
          Theta(Jpnt) = Thetar
          Flux(Jpnt) = 0.0D0
          Speed(Jpnt) = 0.0D0
          Depth(Jpnt) = Dlength
          Ltrail(Jpnt) = 0
          Numwaves = Numwaves + 1
          IF ( Numwaves.GE.NWAV ) THEN
            WRITE (*, *) 'TOO MANY WAVES IN UNSAT CELL ',I,Numwaves,
     +                    node,'  PROGRAM TERMINATED IN UZFLOW-1'
            WRITE (IOUT, *) 'TOO MANY WAVES IN UNSAT CELL', I, Numwaves,
     +        node,' PROGRAM TERMINATED IN UZFLOW-1;', 
     +        ' INCREASE NSETS2'
            STOP
          END IF
        ELSE
          Depth(Jpnt) = Dlength
        END IF
      ELSE
        dlength2 = Zoldist + 1.0D0
      END IF
      fm = 0.0D0
      THETAB = Theta(Jpnt)
      FLUXB = Flux(Jpnt)
      Totalflux = 0.00D0
      itester = 0
      ffcheck = (Surflux-Flux(jpntm1+Numwaves))
C
C2------CREATE A NEW WAVE WHEN SURFACE FLUX CHANGES.
C         CALL TRAILWAVE2 IF SURFACE FLUX DECREASES.
C         CALL LEADWAVE2 IF SURFACE FLUX INCREASES.
      IF ( ffcheck.GT.feps2 .OR. ffcheck.LT.-feps2 ) THEN
        Numwaves = Numwaves + 1
        IF ( Numwaves.GE.NWAV ) THEN
          WRITE (*, *) 'TOO MANY WAVES IN UNSAT CELL', I, Numwaves, 
     +              node,'   PROGRAM TERMINATED IN UZFLOW-2'
!          WRITE (IOUT, *) 'TOO MANY WAVES IN UNSAT CELL', I, Numwaves,
!     +        ic,ir,'   PROGRAM TERMINATED IN UZFLOW-2; INCREASE NSETS2'
          STOP
        END IF
      ELSE IF ( Numwaves.EQ.1 ) THEN
        itester = 1
      END IF
C
      IF ( Numwaves.GT.1 ) THEN
        IF ( ffcheck.LT.-feps2 ) THEN
          CALL TRAILWAVE2(Numwaves, I, Flux, Theta, Speed, Depth, 
     +                    Itrwave, Ltrail, Fksat, Eps, Thetas, Thetar, 
     +                    Surflux, Jpnt )
          itrailflg = 1
        END IF
        CALL LEADWAVE2(Numwaves, time, Totalflux, itester, Flux, 
     +                 Theta, Speed, Depth, Itrwave, Ltrail, Fksat, 
     +                 Eps, Thetas, Thetar, Surflux, Oldsflx, Jpnt, 
     +                 feps2, itrailflg, Delt, ffcheck)
      END IF
      IF ( itester.EQ.1 ) THEN
        Totalflux = Totalflux + (Delt-time)*Flux(Jpnt)
        time = 0.0D0
        itester = 0
      END IF
C
C3------CALCULATE VOLUME OF WATER BELOW WATER TABLE.
      IF ( dlength2.LT.Zoldist ) THEN
        j = 2
        jj = 1
        IF ( Depth(jpntp1).GT.dlength2 ) THEN
          DO WHILE ( j.LE.Numwaves )
            IF ( Depth(jpntm1+j).GE.dlength2 ) jj = j
            IF ( j.EQ.jj .AND. Depth(Jpnt+j).LT.dlength2 ) j = Numwaves
            j = j + 1
          END DO
        END IF
        IF ( jj.GT.1 .AND. Numwaves.GT.1 ) THEN
          fm = (Depth(Jpnt)-Depth(jpntp1))*(Theta(Jpnt)-Thetar)
          DO j = 2 + jpntm1, jj - 1
            fm = fm + (Depth(j)-Depth(j+1))*(Theta(j)-Thetar)
          END DO
          fm = fm+(Theta(jpntm1+jj)-Thetar)*(Depth(jpntm1+jj)-dlength2)
        ELSE
          fm = (Depth(Jpnt)-dlength2)*(Theta(Jpnt)-Thetar)
        END IF
        Dlength = dlength2
        Totalflux = Totalflux + fm
        IF ( Totalflux.LT.NEARZERO ) Totalflux = 0.0D0
      END IF
C
C4------CALCULATE UNSATURATED ZONE ET.
      IF ( IETFLG.NE.0 ) THEN
        numwavesd = Numwaves
        CALL TRANSPIRATION(Numwaves, Flux, Theta, Speed, Depth, 
     +                    Itrwave, Ltrail, Fksat, Eps, Thetas, Thetar, 
     +                    Jpnt, Delt, Rateud, Etout, Wiltwc, 
     +                    Rootdepth, numwavesd, land, h, node, 
     +                    celtop, mtflg, kper)
      END IF
C5-----RETURN.
      RETURN
      END SUBROUTINE UZFLOW2

C
C--------SUBROUTINE LEADWAVE2
      SUBROUTINE LEADWAVE2(Numwaves, Time, Totalflux, Itester, Flux, 
     +                     Theta, Speed, Depth, Itrwave, Ltrail, Fksat, 
     +                     Eps, Thetas, Thetar, Surflux, Oldsflx, Jpnt, 
     +                     Feps2, Itrailflg, Delt, ffcheck)
C     ******************************************************************
C     CREATE LEAD WAVE WHEN THE SURFACE FLUX INCREASES AND ROUTE WAVES.
!--------REVISED FOR MODFLOW-2005 RELEASE 1.9, FEBRUARY 6, 2012
C     VERSION 1.0.5:  April 5, 2012
C     ******************************************************************
      USE GWFUZFMODULE, ONLY: NWAV, CLOSEZERO, NEARZERO, THETAB, FLUXB,
     +    FLUXHLD2, ZEROD15, ZEROD9, ZEROD6, CHECKTIME, MORE
      IMPLICIT NONE
C     ------------------------------------------------------------------
C     SPECIFICATIONS:
C     ------------------------------------------------------------------
C     ARGUMENTS
C     ------------------------------------------------------------------
      INTEGER Itester, Jpnt, Numwaves, Itrailflg
      INTEGER Itrwave(NWAV), Ltrail(NWAV)
      REAL Eps, Fksat, Thetas
      DOUBLE PRECISION Depth(NWAV), Theta(NWAV), Flux(NWAV), Speed(NWAV)
      DOUBLE PRECISION Feps2, Totalflux, Surflux, Oldsflx, Thetar, Time,
     +                 Delt, ffcheck
C     ------------------------------------------------------------------
C     LOCAL VARIABLES
C     ------------------------------------------------------------------
      DOUBLE PRECISION bottomtime, shortest, fcheck, fhold, fhold2
      DOUBLE PRECISION eps_m1, timenew, feps3, bottom
      DOUBLE PRECISION thsrinv, epsfksths, timedt, big, f7, f8
      DOUBLE PRECISION ttt, diff, comp1, comp2, ftheta1, ftheta2
      INTEGER idif, iflag, iflag2, iflx, iremove, itrwaveb, j, jj, k, 
     +        kk, l, jpnwavesm1
      INTEGER jpntm1, jpntm2, jpntm3, jpntp1, nwavp1, jjj, km1
      LOGICAL lcheck
C     ------------------------------------------------------------------
      feps3 = Feps2/10.0D0
      eps_m1 = DBLE(Eps) - 1.0D0
      f7 = 0.495D0
      f8 = 1.0D0 - f7
      big = 1.0D30
      thsrinv = 1.0D0/(Thetas-Thetar)
      epsfksths = Eps*Fksat*thsrinv
      jpntp1 = Jpnt + 1
      jpntm1 = Jpnt - 1
      jpntm2 = Jpnt - 2
      jpntm3 = Jpnt - 3
C
C1------INITIALIZE NEWEST WAVE.
      IF ( Itrailflg.EQ.0 ) THEN
        jpnwavesm1 = jpntm1 + Numwaves
 !       ffcheck = Surflux - oldsflx  ! RGN 4/18/2013
        IF ( ffcheck.GT.Feps2 ) THEN
          Flux(jpnwavesm1) = Surflux
          IF ( Flux(jpnwavesm1).LT.NEARZERO ) Flux(jpnwavesm1) = 0.0D0
          Theta(jpnwavesm1) = (((Flux(jpnwavesm1)/Fksat)**(1.0d0/Eps))*
     +                        (Thetas-Thetar)) + Thetar
          IF ( Theta(jpnwavesm1)-Theta(jpnwavesm1-1).GT.feps3 ) THEN
            Speed(jpnwavesm1) = (Flux(jpnwavesm1)-Flux(jpnwavesm1-1))/
     +                          (Theta(jpnwavesm1)-Theta(jpnwavesm1-1))
          ELSE
            Speed(jpnwavesm1) = 0.0D0
          END IF
          Depth(jpnwavesm1) = 0.0D0
          Ltrail(jpnwavesm1) = 0
          Itrwave(jpnwavesm1) = 0
        END IF
      END IF
C
C2------ROUTE ALL WAVES AND INTERCEPTION OF WAVES OVER TIME STEP.

      diff = 1.0D0
      iflx = 0
      FLUXHLD2 = Flux(Jpnt)
      IF ( Numwaves.EQ.0 ) Itester = 1
      IF ( Itester.NE.1 ) THEN
      DO WHILE ( diff.GT.ZEROD6 )
        timedt = Delt - Time
        DO j = 1, Numwaves
          CHECKTIME(j) = 0.0D0
          MORE(j) = 0
        END DO
        j = 2
C
C3------CALCULATE TIME UNTIL A WAVE WILL OVERTAKE A WAVE AHEAD.
        nwavp1 = Numwaves + 1
        DO WHILE ( j.LT.nwavp1 )
          IF ( j.LT.Numwaves ) THEN
            lcheck = (Ltrail(jpntm1+j).NE.0 .AND. Itrwave(Jpnt+j).GT.0)
            IF ( lcheck ) THEN
              DO WHILE ( lcheck )
                kk = j + Itrwave(Jpnt+j)
                IF ( j.GT.2 ) THEN
                  IF ( ABS(Speed(jpntm2+j)-
     +                 Speed(jpntm1+j)).GT.ZEROD15 ) THEN
                    CHECKTIME(j) = (Depth(jpntm1+j)-Depth(jpntm2+j))
     +                            /(Speed(jpntm2+j)-Speed(jpntm1+j))
                  ELSE
                    CHECKTIME(j) = big
                  END IF
                END IF
                IF ( Numwaves.GT.kk ) THEN
                  jj = j
                  j = j + Itrwave(Jpnt+j) + 1
                  lcheck = (Ltrail(jpntm1+j).NE.0 .AND.
     +                     Itrwave(Jpnt+j).GT.0)
C
C4------LEAD WAVE INTERSECTS A TRAIL WAVE.
                  fhold = 0.0D0
                  IF ( ABS(Theta(jpntm1+jj)-Thetar).GT.ZEROD15 )
     +                fhold = (f7*Theta(jpntm2+j)+f8*Theta(jpntm3+j)-
     +                        Thetar)/(Theta(jpntm1+jj)-Thetar)
                  fhold2 = (Speed(jpntm1+jj)
     +                             *(fhold**eps_m1)-Speed(jpntm1+j))
                  IF ( abs(fhold2).LT.ZEROD15 ) fhold2 = ZEROD15
                    CHECKTIME(j) = (Depth(jpntm1+j)-Depth(jpntm1+jj)
     +                             *(fhold**eps_m1))/fhold2
                ELSE
                  j = j + 1
                  lcheck = (Ltrail(jpntm1+j).NE.0 .AND.
     +                     Itrwave(Jpnt+j).GT.0)
                END IF
              END DO
            ELSE IF ( ABS(Speed(jpntm2+j)-Speed(jpntm1+j)).GT.ZEROD15
     +                .AND. j.NE.1 ) THEN
              CHECKTIME(j) = (Depth(jpntm1+j)-Depth(jpntm2+j))
     +                       /(Speed(jpntm2+j)-Speed(jpntm1+j))
            ELSE
              CHECKTIME(j) = big
            END IF
          ELSE IF ( ABS(Speed(jpntm2+j)-Speed(jpntm1+j)).GT.ZEROD15
     +                .AND. j.NE.1 ) THEN
            CHECKTIME(j) = (Depth(jpntm1+j)-Depth(jpntm2+j))
     +                     /(Speed(jpntm2+j)-Speed(jpntm1+j))
          ELSE
            CHECKTIME(j) = big
          END IF
          j = j + 1
        END DO
        DO j = 2, Numwaves
          IF ( CHECKTIME(j).LT.ZEROD15 ) CHECKTIME(j) = big
        END DO
C
C5------CALCULATE HOW LONG IT WILL TAKE BEFORE DEEPEST WAVE REACHES
C         WATER TABLE.
        bottomtime = big
        IF ( Numwaves.GT.1 ) THEN
Cdep 
          IF ( Speed(jpntp1).GT.0.0D0 ) THEN
            bottom = Speed(jpntp1)
            IF ( bottom.LT.ZEROD15 ) bottom = ZEROD15
            bottomtime = (Depth(Jpnt)-Depth(jpntp1))/bottom
            IF ( bottomtime.LT.ZEROD15 ) bottomtime = ZEROD15
          END IF
        END IF
C
C6------CALCULATE SHORTEST TIME FOR WAVE INTERCEPTION.
        shortest = timedt
        DO j = Numwaves, 3, -1
          IF ( CHECKTIME(j).LE.shortest ) THEN
            MORE(j) = 1
            shortest = CHECKTIME(j)
! Next lines were commented out based on Steve R
!            DO k = j + 1, Numwaves
!              IF ( ABS(CHECKTIME(k)-shortest).GT.CLOSEZERO )
!     +             MORE(k) = 0
!            END DO
          END IF
        END DO
        DO k = 3, Numwaves
          IF ( CHECKTIME(k)>shortest ) MORE(k) = 0
        END DO
        IF ( Numwaves.EQ.2 ) shortest = timedt
C
C7------CHECK IF DEEPEST WAVE REACHES WATER TABLE BEFORE WAVES
C         INTERCEPT EACH OTHER.
        iremove = 0
        timenew = Time
        fcheck = (Time+shortest) - Delt
        IF ( shortest.LT.1.0E-7 ) fcheck = -1.0D0
        IF ( bottomtime.LT.shortest .AND. Time+bottomtime.LE.Delt ) THEN
          j = 2
          DO WHILE ( j.LT.nwavp1 )
C
C8--------ROUTE TRAILING WAVES.
            IF ( Itrwave(jpntm1+j).EQ.0 ) THEN
              Depth(jpntm1+j) = Depth(jpntm1+j) + Speed(jpntm1+j)
     +                          *bottomtime
            ELSE
              jjj = jpntm2 + j
              DO k = j + jpntm1, j + Itrwave(jpntm1+j) - 1
                bottom = Theta(jjj)-Thetar
                IF ( bottom.LT.ZEROD15 ) bottom = ZEROD15
                Depth(k) = Depth(jjj)*(((f7*Theta(k)
     +                     +f8*Theta(k-1)-Thetar)
     +                     /(bottom))**eps_m1)
              END DO
              j = j + Itrwave(jpntm1+j) - 1
            END IF
            j = j + 1
          END DO
          FLUXB = Flux(jpntp1)
          THETAB = Theta(jpntp1)
          iflx = 1
          itrwaveb = 0   !RGN 4/8/2019
          if ( Numwaves >= Jpnt+2 ) itrwaveb = Itrwave(Jpnt+2)   !RGN 4/8/2019
          DO k = 2 + jpntm1, Numwaves
            km1 = k - 1
            Flux(km1) = Flux(k)
            Theta(km1) = Theta(k)
            Speed(km1) = Speed(k)
            Depth(km1) = Depth(k)
            Itrwave(km1) = Itrwave(k)
            Ltrail(km1) = Ltrail(k)
          END DO
          IF ( itrwaveb.EQ.1 ) THEN
            Itrwave(jpntp1) = 0
            Ltrail(jpntp1) = 1
            fhold = (Theta(jpntp1)-Thetar)*thsrinv
            IF ( fhold.LT.NEARZERO ) fhold = 0.0D0
            Speed(jpntp1) = epsfksths * (fhold**eps_m1)
C
C9------CONVERT TRAIL WAVES TO LEAD TRAIL WAVES.
          ELSE IF ( itrwaveb.GT.1 ) THEN
            DO k = jpntp1, Jpnt + itrwaveb
              Itrwave(k) = 0
              Ltrail(k) = 1
              IF ( ABS(Theta(k)-Theta(k-1)).LT.CLOSEZERO ) THEN
                fhold = ((Theta(k)-Thetar)*thsrinv)**Eps
                IF ( fhold.LT.NEARZERO ) fhold = 0.0D0
                Speed(k) = epsfksths * (fhold**eps_m1)
              ELSE
                fhold = ((Theta(k-1)-Thetar)*thsrinv)**Eps
                IF ( fhold.LT.NEARZERO ) fhold = 0.0D0
                ftheta1 = Fksat*fhold
                fhold = ((Theta(k)-Thetar)*thsrinv)**Eps
                IF ( fhold.LT.NEARZERO ) fhold = 0.0D0
                ftheta2 = Fksat*fhold
                Speed(k) = (ftheta1-ftheta2)/(Theta(k-1)-Theta(k))
              END IF
            END DO
          END IF
          iremove = 1
          timenew = Time + bottomtime
          Ltrail(Jpnt) = 0
          Speed(Jpnt) = 0.0D0
C
C10-----CHECK IF WAVES INTERCEPT BEFORE TIME STEP ENDS.
        ELSE IF ( fcheck.LT.0.0d0 .AND. Numwaves.GT.2 ) THEN
          j = 2
          DO WHILE ( j.LT.nwavp1 )
            IF ( Itrwave(jpntm1+j).EQ.0 ) THEN
              Depth(jpntm1+j) = Depth(jpntm1+j) + Speed(jpntm1+j)
     +                          *shortest
            ELSE
C
C11-----ROUTE TRAIL WAVES.
              jjj = jpntm2 + j
              bottom = Theta(jjj)-Thetar
              IF ( bottom.LT.ZEROD15 ) bottom = ZEROD15
              ttt = 1.0D0/bottom
              DO k = j+jpntm1, j + Itrwave(jpntm1+j) - 1
                Depth(k) = Depth(jjj)*(((f7*Theta(k)
     +                     +f8*Theta(k-1)-Thetar)*ttt)**eps_m1)
              END DO
              j = j + Itrwave(jpntm1+j) - 1
            END IF
            j = j + 1
          END DO
C
C12-----REMOVE WAVES THAT HAVE BEEN INTERCEPTED AND UPDATE SPEED
C         OF COMBINED WAVE.
          j = 3
          l = j
          iflag = 0
          DO WHILE ( iflag.EQ.0 )          
            IF ( MORE(j).EQ.1 ) THEN
              l = j
C
C13-----CHECK IF INTERCEPTED WAVES ARE TRAIL WAVES. 
              IF ( Ltrail(jpntm1+j).NE.1 ) THEN
                iflag2 = 0
                k = j - 1
                idif = 0
                DO WHILE ( iflag2.EQ.0 )
                  IF ( Itrwave(jpntm1+k).GT.0 ) THEN
                    iflag2 = 1
                    idif = j - k
                    IF ( idif.EQ.Itrwave(jpntm1+k) )
     +                   Itrwave(jpntm1+k) = Itrwave(jpntm1+k) - 1
                  ELSE
                    k = k - 1
                    IF ( k.EQ.0 ) iflag2 = 1
                  END IF
                END DO
                IF ( j.EQ.3 ) THEN
                  comp1 = ABS(Theta(jpntm1+j)-THETAB)
                  comp2 = ABS(Flux(jpntm1+j)-FLUXB)
                  IF ( comp1.LT.ZEROD9 )
     +                 Theta(jpntm1+j) = THETAB - ZEROD9
                  IF ( comp2.LT.CLOSEZERO )
     +                 Flux(jpntm1+j) = FLUXB - ZEROD15
                  Speed(jpntm1+j) = (Flux(jpntm1+j)-FLUXB)
     +                              /(Theta(jpntm1+j)-THETAB)
                ELSE
                  comp1 = ABS(Theta(jpntm1+j)-Theta(jpntm3+j))
                  comp2 = ABS(Flux(jpntm1+j)-Flux(jpntm3+j))
                  IF ( comp1.LT.ZEROD9 ) Theta(jpntm1+j)
     +                 = Theta(jpntm3+j) - ZEROD9
                  IF ( comp2.LT.CLOSEZERO ) Flux(jpntm1+j)
     +                 = Flux(jpntm3+j) - ZEROD15
                  Speed(jpntm1+j) = (Flux(jpntm1+j)-Flux(jpntm3+j))/
     +                              (Theta(jpntm1+j)-Theta(jpntm3+j))
                END IF
C
C14-----CONVERT REMAINING TRAIL WAVES TO LEAD TRAIL WAVES WHEN
C         WHEN LEAD TRAIL WAVE INTERSECTS A LEAD WAVE.                
              ELSE IF ( Itrwave(Jpnt+j).GT.0 ) THEN
                IF ( ABS(Speed(jpntm2+j)).GT.CLOSEZERO ) THEN
                  DO k = Jpnt + j, jpntm1 + j + Itrwave(Jpnt+j)
                    Ltrail(k) = 1
                    Itrwave(k) = 0
                    IF ( ABS(Theta(k)-Theta(k-1)).LT.CLOSEZERO ) THEN
                      fhold = ((Theta(k)-Thetar)*thsrinv)**Eps
                      IF ( fhold.LT.NEARZERO ) fhold = 0.0D0
                      Speed(k) = epsfksths * (fhold**eps_m1)
                    ELSE
                      fhold = ((Theta(k-1)-Thetar)*thsrinv)**Eps
                      IF ( fhold.LT.NEARZERO ) fhold = 0.0D0
                      ftheta1 = Fksat*fhold
                      fhold = ((Theta(k)-Thetar)*thsrinv)**Eps
                      IF ( fhold.LT.NEARZERO ) fhold = 0.0D0
                      ftheta2 = Fksat*fhold
                      Speed(k) = (ftheta1-ftheta2)/(Theta(k-1)-Theta(k))
                    END IF
                  END DO
                  Ltrail(jpntm1+j) = 0                 
                  IF ( j.EQ.3 ) THEN
                    comp1 = ABS(Theta(jpntm1+j)-THETAB)
                    comp2 = ABS(Flux(jpntm1+j)-FLUXB)
                    IF ( comp1.LT.ZEROD9 )
     +                  Theta(jpntm1+j) = THETAB - ZEROD9
                    IF ( comp2.LT.CLOSEZERO )
     +                   Flux(jpntm1+j) = FLUXB - ZEROD15
                    Speed(jpntm1+j) = (Flux(jpntm1+j)-FLUXB)
     +                                /(Theta(jpntm1+j)-THETAB)
                    IF ( Flux(jpntm1+j)-FLUXB.LT.0.0D0 ) THEN
                      fhold = (Theta(jpntm1+j)-Thetar)*thsrinv
                      IF ( fhold.LT.NEARZERO ) fhold = 0.0D0
                      Speed(jpntm1+j) = epsfksths * (fhold**eps_m1)
                      Ltrail(jpntm1+j) = 1
                    ELSE
                      Speed(jpntm1+j) = (Flux(jpntm1+j)-FLUXB)
     +                                  /(Theta(jpntm1+j)-THETAB)
                    END IF
                  ELSE
                    comp1 = ABS(Theta(jpntm1+j)-Theta(jpntm3+j))
                    comp2 = ABS(Flux(jpntm1+j)-Flux(jpntm3+j))
                    IF ( comp1.LT.ZEROD9 ) Theta(jpntm1+j)
     +                   = Theta(jpntm3+j) - ZEROD9
                    IF ( comp2.LT.CLOSEZERO ) Flux(jpntm1+j)
     +                   = Flux(jpntm3+j) - ZEROD15
                    IF ( Flux(jpntm1+j)-Flux(jpntm3+j).LT.
     +                                                CLOSEZERO ) THEN
                      fhold = (Theta(jpntm1+j)-Thetar)*thsrinv
                      IF ( fhold.LT.NEARZERO ) fhold = 0.0D0
                      Speed(jpntm1+j) = epsfksths * (fhold**eps_m1)
                      Ltrail(jpntm1+j) = 1
                    ELSE
                      Speed(jpntm1+j) = (Flux(jpntm1+j)-Flux(jpntm3+j))
     +                                /(Theta(jpntm1+j)-Theta(jpntm3+j))
                    END IF
                  END IF
                END IF
                iflag2 = 0
                k = j - 1
                idif = 0
                DO WHILE ( iflag2.EQ.0 )
                  IF ( Itrwave(jpntm1+k).GT.0 ) THEN
                    iflag2 = 1
                    idif = j - k
                    IF ( idif.EQ.Itrwave(jpntm1+k) )
     +                   Itrwave(jpntm1+k) = Itrwave(jpntm1+k) - 1
                  ELSE
                    k = k - 1
                    IF ( k.EQ.0 ) iflag2 = 1
                  END IF
                END DO
                j = j + Itrwave(jpntp1+j) + 2
C
C15-----NON TRAIL WAVES INTERCEPTS A NON TRAIL WAVE. 
              ELSE
                Ltrail(jpntm1+j) = 0
                Itrwave(Jpnt+j) = 0
                IF ( j.EQ.3 ) THEN
                  comp1 = ABS(Theta(jpntm1+j)-THETAB)
                  comp2 = ABS(Flux(jpntm1+j)-FLUXB)
                  IF ( comp1.LT.ZEROD9 )
     +                 Theta(jpntm1+j) = THETAB - ZEROD9
                  IF ( comp2.LT.CLOSEZERO )
     +                 Flux(jpntm1+j) = FLUXB - ZEROD15
                  Speed(jpntm1+j) = (Flux(jpntm1+j)-FLUXB)
     +                              /(Theta(jpntm1+j)-THETAB)
                ELSE
                  comp1 = ABS(Theta(jpntm1+j)-Theta(jpntm3+j))
                  comp2 = ABS(Flux(jpntm1+j)-Flux(jpntm3+j))
                  IF ( comp1.LT.ZEROD9 ) Theta(jpntm1+j)
     +                 = Theta(jpntm3+j) - ZEROD9
                  IF ( comp2.LT.CLOSEZERO ) Flux(jpntm1+j)
     +                 = Flux(jpntm3+j) - ZEROD15
                  Speed(jpntm1+j) = (Flux(jpntm1+j)-Flux(jpntm3+j))/
     +                              (Theta(jpntm1+j)-Theta(jpntm3+j))
                END IF
                iflag2 = 0
                k = j - 1
                idif = 0
                DO WHILE ( iflag2.EQ.0 )
                  IF ( Itrwave(jpntm1+k).GT.0 ) THEN
                    iflag2 = 1
                    idif = j - k
                    IF ( idif.EQ.Itrwave(jpntm1+k) ) THEN
                      Itrwave(jpntm1+k) = Itrwave(jpntm1+k) - 1
                      IF ( Theta(jpntm1+j).LE.Theta(jpntm3+j) ) THEN
                        Ltrail(jpntm1+j) = 1
                        fhold = (Theta(jpntm1+j)-Thetar)*thsrinv
                        IF ( fhold.LT.NEARZERO ) fhold = 0.0D0
                        Speed(jpntm1+j) = epsfksths * (fhold**eps_m1)
                      END IF
                    END IF
                  ELSE
                    k = k - 1
                    IF ( k.EQ.0 ) iflag2 = 1
                  END IF
                END DO
              END IF
C
C16-----UPDATE WAVES.
              DO k = l + jpntm1, Numwaves
                km1 = k - 1
                Flux(km1) = Flux(k)
                Theta(km1) = Theta(k)
                Speed(km1) = Speed(k)
                Depth(km1) = Depth(k)
                Itrwave(km1) = Itrwave(k)
                Ltrail(km1) = Ltrail(k)
              END DO
              l = Numwaves + 1
              iremove = iremove + 1
            ELSE IF ( Itrwave(jpntm1+j).GT.0 ) THEN
              j = j + Itrwave(jpntm1+j) - 1
            END IF
            j = j + 1
            IF ( j.GT.Numwaves ) iflag = 1
          END DO
          timenew = timenew + shortest
C
C17-----CALCULATE TOTAL FLUX TO WATER TABLE FOR CONSTANT FLUX
C         DURING REMAINING TIME.
        ELSE
          j = 2
          DO WHILE ( j.LT.nwavp1 )
            IF ( Itrwave(jpntm1+j).EQ.0 ) THEN
              Depth(jpntm1+j) = Depth(jpntm1+j) + Speed(jpntm1+j)
     +                          *timedt
            ELSE
C
C18-----ROUTE TRAILING WAVES.
              jjj = jpntm2 + j
              bottom = Theta(jjj)-Thetar
              IF ( bottom.LT.ZEROD15 ) bottom = ZEROD15
              ttt = 1.0D0/bottom
              DO k = j+jpntm1, j + Itrwave(jpntm1+j) - 1
                Depth(k) = Depth(jjj)*(((f7*Theta(k)
     +                     +f8*Theta(k-1)-Thetar)*ttt)**eps_m1)
              END DO
              j = j + Itrwave(jpntm1+j) - 1
            END IF
            j = j + 1
          END DO
          timenew = Delt
        END IF
        Totalflux = Totalflux + FLUXHLD2*(timenew-Time)
        IF ( iflx.EQ.1 ) THEN
          FLUXHLD2 = Flux(Jpnt)
          iflx = 0
        END IF
C
C19-------REMOVE WAVES THAT WERE INTERCEPTED OR REACHED WATER TABLE.
        Numwaves = Numwaves - iremove
        Time = timenew
        diff = Delt - Time
        IF ( Numwaves.EQ.1 ) THEN
          Itester = 1
          EXIT
        END IF
      END DO
      END IF
C
C20-----RETURN.
      RETURN
      END SUBROUTINE LEADWAVE2
C
C--------SUBROUTINE TRAILWAVE2
C
      SUBROUTINE TRAILWAVE2(Numwaves, I, Flux, Theta, Speed, Depth, 
     +                      Itrwave, Ltrail, Fksat, Eps, Thetas, Thetar,
     +                      Surflux, Jpnt)
      USE GWFUZFMODULE, ONLY: NWAV, NTRAIL, NEARZERO, THETAB, FLUXB,
     +                        FLUXHLD2, ZEROD6
      USE GLOBAL, ONLY: IOUT
C     ******************************************************************
C     INITIALIZE NEW SET OF TRAIL WAVES WHEN SURFACE FLUX DECREASES
!--------REVISED FOR MODFLOW-2005 RELEASE 1.9, FEBRUARY 6, 2012
C     VERSION 1.0.5:  April 5, 2012
C     ******************************************************************
      IMPLICIT NONE
C     ------------------------------------------------------------------
C     SPECIFICATIONS:
C     ------------------------------------------------------------------
C     ARGUMENTS
C     ------------------------------------------------------------------
      REAL Eps, Fksat, Thetas
      INTEGER I, Jpnt, Numwaves, Itrwave(NWAV), Ltrail(NWAV)
      DOUBLE PRECISION Depth(NWAV), Theta(NWAV), Flux(NWAV), Speed(NWAV)
      DOUBLE PRECISION Surflux, Thetar
C     ------------------------------------------------------------------
C     LOCAL VARIABLES
C     ------------------------------------------------------------------
      DOUBLE PRECISION smoist, smoistinc, ftrail, fhold, eps_m1, feps3
      DOUBLE PRECISION thsrinv, epsfksths
      REAL fnuminc
      INTEGER j, jj, jk, kk, numtrail2, jpnwavesm1, jpnwavesm2, jpntpjm1
      INTEGER jpntm1, jpntm2
C     ------------------------------------------------------------------
      eps_m1 = DBLE(Eps) - 1.0D0
      THETAB = Theta(Jpnt)
      FLUXB = Flux(Jpnt)
      numtrail2 = NTRAIL
      jpntm1 = Jpnt - 1
      jpntm2 = Jpnt - 2
      jpnwavesm1 = jpntm1 + Numwaves
      jpnwavesm2 = jpnwavesm1 - 1
      feps3 = ZEROD6
      thsrinv = 1.0d0/(Thetas-Thetar)
      epsfksths = Eps*Fksat*thsrinv
C1------INITIALIZE TRAILING WAVES.
      kk = 1
      FLUXHLD2 = Flux(Jpnt)
      IF ( Surflux.LT.NEARZERO ) Surflux = 0.0D0
      smoist = (((Surflux/Fksat)**(1.0/Eps))*(Thetas-Thetar)) + Thetar
      IF ( Theta(jpnwavesm2)-smoist.GT.feps3 ) THEN
        fnuminc = 0.0d0
        DO jk = 1, NTRAIL
          fnuminc = fnuminc + FLOAT(jk)
        END DO
        smoistinc = (Theta(jpnwavesm2)-smoist)/(fnuminc-1.0d0)
        jj = NTRAIL
        ftrail = NTRAIL + 1
        DO j = Numwaves, Numwaves + numtrail2 - 1
          IF ( j.GT.NWAV ) THEN
            WRITE (*, *) 'TOO MANY WAVES IN UNSAT CELL', I, Numwaves, 
     +                   '   PROGRAM TERMINATED IN TRAILWAVE2 UZF - 2'
            WRITE (IOUT, *) 'TOO MANY WAVES IN UNSAT CELL', I, Numwaves,
     +              '   PROGRAM TERMINATED IN UZFLOW-2; INCREASE NSETS2'
            STOP
          END IF
          jpntpjm1 = jpntm1 + j
          Ltrail(jpntpjm1) = 0
          Itrwave(jpntpjm1) = 0
          IF ( j.GT.Numwaves ) THEN
            Theta(jpntpjm1) = Theta(jpntm2+j)
     +                        - ((ftrail-FLOAT(jj))*smoistinc)
          ELSE
            Theta(jpntpjm1) = Theta(jpntm2+j) - feps3
          END IF
          jj = jj - 1
          IF ( Theta(jpntpjm1).LE.Thetar+feps3 ) Theta(jpntpjm1)
     +         = Thetar + feps3
          Flux(jpntpjm1) = Fksat*(((Theta(jpntpjm1)-Thetar)
     +                     *thsrinv)**Eps)
          IF ( j.EQ.Numwaves ) THEN
            fhold = (Theta(jpntpjm1)-Thetar)*thsrinv
            IF ( fhold.LT.NEARZERO ) fhold = 0.0D0
            Speed(jpntpjm1) = epsfksths * (fhold**eps_m1)
          ELSE
            Speed(jpntpjm1) = 0.0D0
          END IF
          kk = kk + 1
          Depth(jpntpjm1) = 0.0D0
        END DO
        Itrwave(Jpnt+Numwaves) = numtrail2 - 1
        Ltrail(jpnwavesm1) = 1
        Numwaves = Numwaves + numtrail2 - 1
        IF ( Numwaves.GE.NWAV ) THEN
          WRITE (*, *) 'TOO MANY WAVES IN UNSAT CELL', I, Numwaves, 
     +                 '   PROGRAM TERMINATED IN UZFLOW-4'
          WRITE (IOUT, *) 'TOO MANY WAVES IN UNSAT CELL', I, Numwaves, 
     +              '   PROGRAM TERMINATED IN UZFLOW-4; INCREASE NSETS2'
          STOP
        END IF
      ELSE
        Ltrail(jpnwavesm1) = 1
        Itrwave(jpnwavesm1) = 0
        Theta(jpnwavesm1) = Theta(jpnwavesm2)
        Depth(jpnwavesm1) = 0.0D0
        fhold = (Theta(jpnwavesm1)-Thetar)*thsrinv
        IF ( fhold.LT.NEARZERO ) fhold = 0.0D0
        Speed(jpnwavesm1) = epsfksths * (fhold**eps_m1)
        Flux(jpnwavesm1) = Fksat*(((Theta(jpnwavesm1)-Thetar)
     +                     *thsrinv)**Eps)
        Theta(jpnwavesm1) = smoist
      END IF
C
C2------RETURN.
      RETURN
      END SUBROUTINE TRAILWAVE2
C
C--------SUBROUTINE TRANSPIRATION
      SUBROUTINE TRANSPIRATION(Numwaves, Flux, Theta, Speed, Depth, 
     +                        Itrwave, Ltrail, Fksat, Eps, Thetas, 
     +                        Thetar, Jpnt, Etime, Rateud, Etout, 
     +                        Wiltwc1, Rootdepth, Nwv, land, h, node,
     +                        celtop, mtflg, kper)
C     ******************************************************************
C     REMOVE WATER FROM UNSATURATED ZONE CAUSED BY EVAPOTRANSPIRATION
C     ******************************************************************
      USE GWFUZFMODULE, ONLY: NWAV, NEARZERO, ZEROD6, RTSOLUTE, GRIDET,
     +                        Closezero, AIR_ENTRY, H_ROOT, ZEROD15,
     +                        ZEROD9, ZEROD7,ETOFH_FLAG, ROOTACT
      USE GLOBAL,       ONLY: NLAY, BOT, TOP, IOUT, NROW, NCOL
      IMPLICIT NONE
C     ------------------------------------------------------------------
C     SPECIFICATIONS:
C     ------------------------------------------------------------------
      DOUBLE PRECISION, EXTERNAL :: Rate_ET_Z, CAPH
C     ------------------------------------------------------------------
C     ARGUMENTS

C     ------------------------------------------------------------------
      INTEGER Jpnt, Numwaves, Nwv, land, ic, ir, mtflg
      INTEGER Itrwave(NWAV), Ltrail(NWAV), kper, node
      REAL Eps, Fksat, Rootdepth, Thetas, Wiltwc1, Wiltwc
      DOUBLE PRECISION Depth(NWAV), Theta(NWAV), Flux(NWAV), Speed(NWAV)
      DOUBLE PRECISION Thetar, Etout, Rateud, Etime, h, celtop
C     ------------------------------------------------------------------
C     LOCAL VARIABLES
C     ------------------------------------------------------------------
      DOUBLE PRECISION diff, thetaout, fm, st, fhold, eps_m1
      DOUBLE PRECISION depth2, theta2, flux2, speed2, dzero
      DOUBLE PRECISION thsrinv, epsfksths, avwat1, avwat, FMP
      DIMENSION depth2(Nwv), theta2(Nwv), flux2(Nwv), speed2(Nwv)
      DOUBLE PRECISION feps, ftheta1, ftheta2, depthinc, depthsave
      DOUBLE PRECISION ghdif, fm1, totalwc, totalwc1, HA, FKTHO, HROOT
      DOUBLE PRECISION HCAP, PET, FACTOR, THO, bottom, etoutold, ROOT
      double precision zerod2, zerod4, zerod5, zerod10, done, zerod30
      INTEGER ihold, ii, inck, itrwaveyes, j, jhold, jk, kj, kk, numadd,
     +        ltrail2(Nwv), itrwave2(Nwv), icheckwilt, icheckitr, jkp1,
     +        kjm1, itest, k
      INTEGER jpntm1, jpntp1, kknt, jj, nwavm1, iset, node2
C     ------------------------------------------------------------------
C
C1------INITIALIZE VARIABLES.
      done = 1.0d0
      dzero = 0.0d0
      zerod2 = 1.0d-2
      zerod4 = 1.0d-4
      zerod5 = 1.0d-5
      zerod30 = 1.0d-30
      zerod10 = 1.0d-10
      FACTOR = DONE+ZEROD2
      etoutold = dzero
      if ( Rootdepth < zerod7 ) return
      if ( Thetas-Thetar < zerod7 ) return
      pet = Rateud*Rootdepth
      eps_m1 = DBLE(Eps) - done
      HA = dzero
      HROOT = dzero
      ROOT = dzero
      IF ( ETOFH_FLAG.GT.0 ) THEN
        HA = AIR_ENTRY(node)
        HROOT = H_ROOT(node)
        ROOT = ROOTACT(node)
      END IF
      icheckwilt = 0
      thetaout = Etime*Rateud
      if ( thetaout.LE.zerod10 ) return
      thsrinv = 1.0d0/(Thetas-Thetar) 
      epsfksths = Eps*Fksat*thsrinv
      Etout = dzero
      feps = zerod5
      jpntm1 = Jpnt - 1
      jpntp1 = Jpnt + 1
      FMP = dzero
      fm = dzero
      DO ii = 1, Nwv
        depth2(ii) = Depth(ii)
        theta2(ii) = Theta(ii)
        flux2(ii) = Flux(ii)
        speed2(ii) = Speed(ii)
        ltrail2(ii) = Ltrail(ii)
        itrwave2(ii) = Itrwave(ii)
      END DO
      IF ( Wiltwc1.LT.Thetar+.00001D0 ) Wiltwc1 = Thetar + .00001D0
      Wiltwc = Wiltwc1 - Thetar
      numadd = 0
      st = dzero
      DO ii = jpntm1 + Numwaves, Jpnt, -1
        IF ( ii.EQ.jpntm1+Numwaves ) THEN
          st = st + Depth(ii)*Theta(ii)
        ELSE
          st = st + (Depth(ii)-Depth(ii+1))*Theta(ii)
        END IF
      END DO
      itest = 0
      k=0
C MASTER LOOP FOR REDUCING ACTUAL ET TO POTENTIAL ET.
      do while ( itest == 0 )
        k = k + 1
!RESET AND TRY AGAIN
          DO ii = 1, Nwv
            Depth(ii) = depth2(ii)
            Theta(ii) = theta2(ii)
            Flux(ii) = flux2(ii)
            Speed(ii) = speed2(ii)
            Ltrail(ii) = ltrail2(ii)
            Itrwave(ii) = itrwave2(ii)
          END DO
          Numwaves = Nwv
          Etout = dzero
C
C2------ONE WAVE IN PROFILE THAT IS SHALLOWER THAN ET EXTINCTION DEPTH.
        IF ( Numwaves.EQ.1 .AND. Depth(Jpnt).LE.Rootdepth ) THEN
          IF ( ETOFH_FLAG.GT.0 ) THEN
            THO = Theta(Jpnt)
            FKTHO = Flux(Jpnt)
            HCAP = CAPH(Thetar,THO,Thetas,HA,Eps)
            thetaout = Rate_ET_Z(FACTOR,FKTHO,HROOT,HCAP,ROOT)
          END IF 
          IF ( (Theta(Jpnt)-thetaout).GT.Thetar+Wiltwc ) THEN
            Theta(Jpnt) = Theta(Jpnt) - thetaout
            Flux(Jpnt) = Fksat*(((Theta(Jpnt)-Thetar)*thsrinv)**Eps)
          ELSE IF ( Theta(Jpnt).GT.Thetar+Wiltwc ) THEN
            Theta(Jpnt) = Thetar + Wiltwc
            Flux(Jpnt) = Fksat*(((Theta(Jpnt)-Thetar)*thsrinv)**Eps)
          END IF
C
C3------MULTIPLE WAVES BUT SHALLOWEST WAVE IS DEEPER THAN ET EXTINCTION
C         DEPTH.
        ELSE IF ( Numwaves.GT.1 .AND. Depth(jpntm1+Numwaves).GT.
     +            Rootdepth) THEN
          IF ( ETOFH_FLAG.GT.0 ) THEN
            THO = Theta(jpntm1+Numwaves)
            FKTHO = Flux(jpntm1+Numwaves)
            HCAP = CAPH(Thetar,THO,Thetas,HA,Eps)
            thetaout = Rate_ET_Z(FACTOR,FKTHO,HROOT,HCAP,ROOT)
          END IF 
          IF ( Theta(jpntm1+Numwaves)-thetaout.GT.Thetar+Wiltwc ) THEN
            Theta(Jpnt+Numwaves) = Theta(jpntm1+Numwaves) - thetaout
            numadd = 1
          ELSE IF ( Theta(jpntm1+Numwaves).GT.Thetar+Wiltwc ) THEN
            Theta(Jpnt+Numwaves) = Thetar + Wiltwc
            numadd = 1
          END IF
          fhold = Theta(jpntm1+Numwaves) - Theta(Jpnt+Numwaves)
          IF ( numadd.EQ.1 .AND. fhold.GT.NEARZERO) THEN
            Flux(Jpnt+Numwaves) = Fksat*(((Theta(Jpnt+Numwaves)-Thetar)
     +                            *thsrinv)**Eps)
            bottom  = Theta(jpntm1+Numwaves)-Theta(Jpnt+Numwaves)
          IF ( bottom.LT.ZEROD15 ) bottom = ZEROD15
            Speed(Jpnt+Numwaves) = (Flux(jpntm1+Numwaves)-
     +                              Flux(Jpnt+Numwaves))/bottom
            Depth(Jpnt+Numwaves) = Rootdepth
            Itrwave(Jpnt+Numwaves) = 0
            Ltrail(Jpnt+Numwaves) = 1
            Numwaves = Numwaves + 1
            IF ( Numwaves.GT.NWAV ) THEN
           WRITE (*, *) 'TOO MANY WAVES IN UNSAT CELL',node, Numwaves,
     +                  '   PROGRAM TERMINATED IN TRANSPIRATION UZF - 3'
           WRITE (IOUT, *)'TOO MANY WAVES IN UNSAT CELL',node,Numwaves,
     +              '   PROGRAM TERMINATED IN UZFLOW-3; INCREASE NSETS2'
            STOP
          END IF
          ELSE
            numadd = 0
          END IF
C
C4------ONLY ONE WAVE IS DEEPER THAN ET EXTINCTION DEPTH.
        ELSE IF ( Numwaves.EQ.1 ) THEN
          IF ( ETOFH_FLAG.GT.0 ) THEN
            THO = Theta(jpntp1)
            FKTHO = Flux(jpntp1)
            HCAP = CAPH(Thetar,THO,Thetas,HA,Eps)
            thetaout = Rate_ET_Z(FACTOR,FKTHO,HROOT,HCAP,ROOT)
          END IF
          IF ( (Theta(Jpnt)-thetaout).GT.Thetar+Wiltwc ) THEN
            IF ( thetaout.GT.NEARZERO ) THEN
              Theta(jpntp1) = Theta(Jpnt) - thetaout
              Flux(jpntp1) = Fksat*(((Theta(jpntp1)-Thetar)*
     +                       thsrinv)**Eps)
              Depth(jpntp1) = Rootdepth
              bottom  = Theta(Jpnt)-Theta(jpntp1)
              IF ( bottom.LT.ZEROD15 ) bottom = ZEROD15
              Speed(jpntp1) = (Flux(Jpnt)-Flux(jpntp1))/bottom
              Itrwave(jpntp1) = 0
              Ltrail(jpntp1) = 1
              Numwaves = Numwaves + 1
          IF ( Numwaves.GT.NWAV ) THEN
           WRITE (*, *) 'TOO MANY WAVES IN UNSAT CELL',node, Numwaves,
     +                  '   PROGRAM TERMINATED IN TRANSPIRATION UZF - 4'
           WRITE (IOUT, *)'TOO MANY WAVES IN UNSAT CELL',node,Numwaves,
     +              '   PROGRAM TERMINATED IN UZFLOW-4; INCREASE NSETS2'
            STOP
          END IF
            END IF
          ELSE IF ( Theta(Jpnt).GT.Thetar+Wiltwc ) THEN
            IF ( thetaout.GT.NEARZERO ) THEN
              Theta(jpntp1) = Thetar + Wiltwc
              Flux(jpntp1) = Fksat*(((Theta(jpntp1)-
     +                       Thetar)*thsrinv)**Eps)
              bottom  = Theta(Jpnt)-Theta(jpntp1)
              IF ( bottom.LT.ZEROD15 ) bottom = ZEROD15
              Speed(jpntp1) = (Flux(Jpnt)-Flux(jpntp1))/bottom
              Itrwave(jpntp1) = 0
              Ltrail(jpntp1) = 1
              Numwaves = Numwaves + 1
        IF ( Numwaves.GT.NWAV ) THEN
           WRITE (*, *) 'TOO MANY WAVES IN UNSAT CELL',node, Numwaves,
     +                  '   PROGRAM TERMINATED IN TRANSPIRATION UZF - 5'
           WRITE (IOUT, *)'TOO MANY WAVES IN UNSAT CELL',node,Numwaves,
     +              '   PROGRAM TERMINATED IN UZFLOW-5; INCREASE NSETS2'
            STOP
          END IF
            END IF
          END IF
        ELSE
C
C5------MULTIPLE WAVES AND ET EXTINCTION DEPTH FALL BETWEEN DEEPEST 
C         AND SHALLOWEST WAVE.
          IF ( Depth(Jpnt).GT.Rootdepth ) THEN
            j = Jpnt + Numwaves - 2
            jk = 0
C
C6------LOCATE ET EXTINCTION DEPTH BETWEEN WAVES.
            DO WHILE ( jk.EQ.0 )
              diff = Depth(j) - Rootdepth
              IF ( diff.LE.0.0 ) THEN
                j = j - 1
              ELSE
                jk = 1
              END IF
            END DO
            kk = j
            itrwaveyes = 0
            IF ( Theta(j).GT.Thetar+Wiltwc ) THEN
              DO WHILE ( kk.GE.Jpnt )
                IF ( Itrwave(kk).GT.0 ) THEN
                  IF ( kk+Itrwave(kk)-1.GT.j ) THEN
                    itrwaveyes = kk
                    kk = jpntm1
                  END IF
                END IF
                kk = kk - 1
              END DO
C
C7------CREATE A NEW WAVE AT ET EXTINCTION DEPTH.
              IF ( ABS(diff).GT.feps ) THEN
                DO kj = Jpnt + Numwaves, j + 1, -1
                  kjm1 = kj - 1
                  Theta(kj) = Theta(kjm1)
                  Speed(kj) = Speed(kjm1)
                  Flux(kj) = Flux(kjm1)
                  Depth(kj) = Depth(kjm1)
                  Itrwave(kj) = Itrwave(kjm1)
                  Ltrail(kj) = Ltrail(kjm1)
                END DO
                j = j + 1
                IF ( itrwaveyes.GT.0 ) THEN
                   bottom  = Depth(itrwaveyes-1)
              IF ( bottom.LT.ZEROD9 ) bottom = ZEROD9
                  Theta(j) = ((Rootdepth/bottom)**(1.0D0/
     +                    eps_m1))*(Theta(itrwaveyes-1)-Thetar) + Thetar
                  Flux(j) = Fksat*(((Theta(j)-Thetar)*thsrinv)**Eps)
                  fhold = (Theta(j)-Thetar)*thsrinv
                  IF ( fhold.LT.NEARZERO ) fhold = dzero
                  Speed(j) = epsfksths * (fhold**eps_m1)
                END IF
                Depth(j) = Rootdepth
                Numwaves = Numwaves + 1
        IF ( Numwaves.GT.NWAV ) THEN
           WRITE (*, *) 'TOO MANY WAVES IN UNSAT CELL',node, Numwaves,
     +                  '   PROGRAM TERMINATED IN TRANSPIRATION UZF - 6'
           WRITE (IOUT, *)'TOO MANY WAVES IN UNSAT CELL',node,Numwaves,
     +              '   PROGRAM TERMINATED IN UZFLOW-6; INCREASE NSETS2'
            STOP
         END IF
              END IF
              IF ( itrwaveyes.GT.0 ) THEN
                ihold = Itrwave(itrwaveyes)
                Itrwave(itrwaveyes) = j - itrwaveyes
                IF ( Itrwave(itrwaveyes).LT.0 ) Itrwave(itrwaveyes) = 0
C
C8------CONVERT TRAIL WAVES SPLIT BY ET EXTINCTION DEPTH TO
C         LEAD TRAIL WAVES IF WATER CONTENT ABOVE EXTINCTION WATER
C         CONTENT.
!              DO kj = j + 1, j + 1 + ihold - Itrwave(itrwaveyes)
                DO kj = j + 1, j + ihold - Itrwave(itrwaveyes)
                  Ltrail(kj) = 1
                  Itrwave(kj) = 0
                  IF ( ABS(Theta(kj)-Theta(kj-1)).LT.ZEROD6 ) THEN
                    fhold = ((Theta(kj)-Thetar)*thsrinv)**Eps
                    IF ( fhold.LT.NEARZERO ) fhold = dzero
                    Speed(kj) = epsfksths * (fhold**eps_m1)
                  ELSE
                    fhold = ((Theta(kj-1)-Thetar)*thsrinv)**Eps
                    IF ( fhold.LT.NEARZERO ) fhold = dzero
                    ftheta1 = Fksat*fhold
                    fhold = ((Theta(kj)-Thetar)*thsrinv)**Eps
                    IF ( fhold.LT.NEARZERO ) fhold = dzero
                    ftheta2 = Fksat*fhold
                    bottom  = Theta(kj-1)-Theta(kj)
                    IF ( bottom.LT.ZEROD15 ) bottom = ZEROD15
                    Speed(kj) = (ftheta1-ftheta2)/bottom
                  END IF
                END DO
              END IF
              kk = j
            ELSE
              jhold = jpntm1 + Numwaves
              ii = j + 1
              DO WHILE ( ii.LT.jpntm1+Numwaves )
                IF ( Theta(ii).GT.Thetar+Wiltwc ) THEN
                  jhold = ii
                  ii = Jpnt + Numwaves
                END IF
                ii = ii + 1
              END DO
              j = jhold
              kk = jhold
            END IF
          ELSE
            kk = Jpnt
          END IF
C
C9------ALL WAVES SHALLOWER THAN ET EXTINCTION DEPTH.        
          DO WHILE ( kk.LE.jpntm1+Numwaves )
            IF ( ETOFH_FLAG.GT.0 ) THEN
              THO = Theta(kk)
              FKTHO = Flux(kk)
              HCAP = CAPH(Thetar,THO,Thetas,HA,Eps)
              thetaout = Rate_ET_Z(FACTOR,FKTHO,HROOT,HCAP,ROOT)
            END IF
            inck = 0
            IF ( Itrwave(kk+1).EQ.0 ) THEN
              IF ( Theta(kk).GT.Thetar+Wiltwc ) THEN
                IF ( Theta(kk)-thetaout.GT.Thetar+Wiltwc ) THEN
                  Theta(kk) = Theta(kk) - thetaout
                ELSE IF ( Theta(kk).GT.Thetar+Wiltwc ) THEN
                  Theta(kk) = Thetar + Wiltwc
                END IF
                IF ( kk.EQ.Jpnt ) THEN
                  Flux(kk) = Fksat*(((Theta(kk)-Thetar)*thsrinv)**Eps)
                  Itrwave(kk) = 0
                  Ltrail(kk) = 0
                ELSE IF ( Theta(kk-1).GE.Theta(kk) ) THEN
                  IF ( ABS(Theta(kk)-Theta(kk-1)).LT.ZEROD6 ) THEN
                    fhold = ((Theta(kk)-Thetar)*thsrinv)**Eps
                    IF ( fhold.LT.NEARZERO ) fhold = dzero
                    Speed(kk) = epsfksths * (fhold**eps_m1)
                  ELSE
                    fhold = ((Theta(kk-1)-Thetar)*thsrinv)**Eps
                    IF ( fhold.LT.NEARZERO ) fhold = dzero
                    ftheta1 = Fksat*fhold
                    fhold = ((Theta(kk)-Thetar)*thsrinv)**Eps
                    IF ( fhold.LT.NEARZERO ) fhold = dzero
                    ftheta2 = Fksat*fhold
                    bottom  = Theta(kk-1)-Theta(kk)
                    IF ( bottom.LT.ZEROD15 ) bottom = ZEROD15
                    Speed(kk) = (ftheta1-ftheta2)/bottom
                  END IF
                  Flux(kk) = Fksat*(((Theta(kk)-Thetar)*thsrinv)**Eps)
                  Ltrail(kk) = 1
                  Itrwave(kk) = 0
                ELSE
                  Flux(kk) = Fksat*(((Theta(kk)-Thetar)*thsrinv)**Eps)
                  bottom  = Theta(kk)-Theta(kk-1)
                  IF ( bottom.LT.ZEROD15 ) bottom = ZEROD15
                  Speed(kk) = (Flux(kk)-Flux(kk-1))/bottom
                  Itrwave(kk) = 0
                  Ltrail(kk) = 0
                END IF
              END IF
              IF ( Ltrail(kk).EQ.1 ) THEN
                IF ( ABS(Theta(kk)-Theta(kk-1)).LT.ZEROD6 ) THEN
                  fhold = ((Theta(kk)-Thetar)*thsrinv)**Eps
                  IF ( fhold.LT.NEARZERO ) fhold = dzero
                  Speed(kk) = epsfksths * (fhold**eps_m1)
                ELSE
                  fhold = ((Theta(kk-1)-Thetar)*thsrinv)**Eps
                  IF ( fhold.LT.NEARZERO ) fhold = dzero
                  ftheta1 = Fksat*fhold
                  fhold = ((Theta(kk)-Thetar)*thsrinv)**Eps
                  IF ( fhold.LT.NEARZERO ) fhold = dzero
                  ftheta2 = Fksat*fhold
                  bottom  = Theta(kk-1)-Theta(kk)
                  IF ( bottom.LT.ZEROD15 ) bottom = ZEROD15
                  Speed(kk) = (ftheta1-ftheta2)/bottom
                END IF
              END IF
            ELSE
              inck = Itrwave(kk+1)
              icheckwilt = 0
              DO kj = kk, kk + inck
                IF ( Theta(kj)-thetaout.GT.Thetar+Wiltwc ) THEN
                  Theta(kj) = Theta(kj) - thetaout
                ELSE IF ( Theta(kj).GT.Thetar+Wiltwc ) THEN
                  Theta(kj) = Thetar + Wiltwc
                  IF ( icheckwilt.EQ.0 ) icheckwilt = kj
                END IF
                IF ( ABS(Theta(kj)-Theta(kj-1)).LT.ZEROD6 .OR. kj.EQ.kk
     +               ) THEN
                  fhold = ((Theta(kj)-Thetar)*thsrinv)**Eps
                  IF ( fhold.LT.NEARZERO ) fhold = dzero
                  Speed(kj) = epsfksths * (fhold**eps_m1)
                  fhold = Theta(kj)-Thetar
                  IF ( fhold < ZEROD15 ) fhold = ZEROD15
                  Flux(kj) = Fksat*((fhold*thsrinv)**Eps)
                  Ltrail(kj) = 1
                  Itrwave(kj) = 0
                ELSE
                  fhold = Theta(kj-1)-Thetar
                  IF ( fhold < ZEROD15 ) fhold = ZEROD15
                  fhold = (fhold*thsrinv)**Eps
                  ftheta1 = Fksat*fhold
                  fhold = Theta(kj)-Thetar
                  IF ( fhold < ZEROD15 ) fhold = ZEROD15
                  fhold = (fhold*thsrinv)**Eps
                  ftheta2 = Fksat*fhold
                  bottom  = Theta(kj-1)-Theta(kj)
                  IF ( bottom.LT.ZEROD15 ) bottom = ZEROD15
                  Speed(kj) = (ftheta1-ftheta2)/bottom
                  fhold = Theta(kj)-Thetar
                  IF ( fhold < ZEROD15 ) fhold = ZEROD15
                  Flux(kj) = Fksat*((fhold*thsrinv)**Eps)
                  Ltrail(kj) = 1
                  Itrwave(kj) = 0
                END IF
              END DO
           END IF
            kk = kk + inck + 1
          END DO
        END IF
C
C10-----CALCULATE ACTUAL ET.
        kj = Jpnt
        icheckitr = 0
        DO WHILE ( kj.LE.Jpnt+Numwaves-2 )
          IF ( Itrwave(kj).GT.0 ) icheckitr = kj + Itrwave(kj) - 1
          IF ( ABS(Theta(kj)-Theta(kj+1)).LT.ZEROD6 ) THEN
            IF ( kj.GT.icheckitr ) THEN
              IF ( Itrwave(kj+2).EQ.0 ) THEN
                DO jk = kj + 1, Jpnt + Numwaves - 2
                  jkp1 = jk + 1
                  Theta(jk) = Theta(jkp1)
                  Speed(jk) = Speed(jkp1)
                  Flux(jk) = Flux(jkp1)
                  Depth(jk) = Depth(jkp1)
                  Itrwave(jk) = Itrwave(jkp1)
                  Ltrail(jk) = Ltrail(jkp1)
                END DO
                kj = kj - 1
                Numwaves = Numwaves - 1
              END IF
            END IF
          END IF
          kj = kj + 1
        END DO
        fm = dzero
        DO ii = jpntm1 + Numwaves, Jpnt, -1
          IF ( ii.EQ.jpntm1+Numwaves ) THEN
            fm = fm + Depth(ii)*Theta(ii)
          ELSE
            fm = fm + (Depth(ii)-Depth(ii+1))*Theta(ii)
          END IF
        END DO
C
C11-----SET ETOUT TO ZERO WHEN ET DEMAND LESS THAN ROUNDOFF ERROR.
        Etout = st - fm
        fmp = Etout/Etime
        IF ( Etout.LT.dzero ) THEN
          DO ii = 1, Nwv
            Depth(ii) = depth2(ii)
            Theta(ii) = theta2(ii)
            Flux(ii) = flux2(ii)
            Speed(ii) = speed2(ii)
            Ltrail(ii) = ltrail2(ii)
            Itrwave(ii) = itrwave2(ii)
          END DO
          Numwaves = Nwv
          Etout = dzero
          itest = 1
      END IF
          if ( etout > zerod30 ) then
             if( abs((etout-etoutold)/etout) < zerod5 ) then
               itest = 1
             elseif ( abs(fmp/pet - done) > zerod2 ) then
              factor = factor/(fmp/pet)
             end if
          else
            itest = 1
          end if
        etoutold = etout
!        FMP = FM
        IF ( K.GT.20 .and. FMP-PET .GT. 0.0 ) THEN
          write(iout,222)'PET DIFF ERROR, CELL ', node,FMP-PET,PET
          itest = 1
        ELSEIF ( ETOFH_FLAG == 0 ) THEN
          itest = 1
        END IF
      END DO
  222 format(a20,i0,2e20.10)
 ! Calculate ET by grid cell for MT3D
      IF ( RTSOLUTE.GT.0 .AND. mtflg.EQ.1) THEN 
        depthsave = dzero
        ghdif = Celtop - H
        iset = 1
        totalwc = 0.0
        totalwc1 = 0.0
        DO kknt =land, NLAY
          IF ( Etout.GT.Closezero ) THEN
            node = (kknt-1)*NROW*NCOL + node
            node2 = (kknt-1)*NROW*NCOL + node
            IF ( (kknt - 1)==land ) THEN
              depthinc = celtop - BOT(node)
            ELSE
              depthinc = TOP(node2) - BOT(node)
            END IF
            IF (depthinc.GT.CLOSEZERO ) THEN         
              IF ( depthsave.LT.ghdif ) THEN
                depthsave = depthsave + depthinc
                IF ( depthsave.GT.ghdif ) THEN
                  depthsave = ghdif
                  depthinc = TOP(node2) - H
                END IF
 ! Before ET.
                fm = dzero
                jj = 1
                jk = Nwv
                nwavm1 = jk-1
                DO WHILE ( jk.GT.iset-1 )
                  IF ( Depth2(jk)-depthsave.LT.dzero ) jj = jk
                    jk = jk - 1
                END DO
                IF ( jj.GT.iset ) THEN
                  fm = fm + (Theta2(jj-1)-Thetar)
     +                 *(depthsave-Depth2(jj))
                  DO j = jj, nwavm1
                    fm = fm + (Theta2(j)-Thetar)
     +                 *(Depth2(j)-Depth2(j+1))
                  END DO
                  fm = fm + (Theta2(Nwv)-Thetar)
     +                 *Depth2(Nwv)
                ELSE
                  fm = fm + (Theta2(Nwv)-Thetar)*depthsave
                END IF
                avwat = fm - totalwc
                totalwc = fm
  ! After ET.
                fm1 = dzero
                jj = 1
                jk = Numwaves
                nwavm1 = jk-1
                DO WHILE ( jk.GT.iset-1 )
                  IF ( Depth(jk)-depthsave.LT.dzero ) jj = jk
                    jk = jk - 1
                END DO
                IF ( jj.GT.iset ) THEN
                  fm1 = fm1 + (Theta(jj-1)-Thetar)
     +                 *(depthsave-Depth(jj))
                  DO j = jj, nwavm1
                    fm1 = fm1 + (Theta(j)-Thetar)
     +                   *(Depth(j)-Depth(j+1))
                  END DO
                  fm1 = fm1 + (Theta(Numwaves)-Thetar)
     +                 *Depth(Numwaves)
                ELSE
                  fm1 = fm1 + (Theta(Numwaves)-Thetar)*depthsave
                END IF
                avwat1 = fm1 - totalwc1
                totalwc1 = fm1
                GRIDET(node) = (avwat - avwat1)
                IF ( GRIDET(node).LT.Closezero ) 
     +              GRIDET(node) = dzero
              END IF
            END IF
          ELSE
            GRIDET(node) = dzero
          END IF
        END DO
      END IF
C12-----RETURN.
      RETURN
      END SUBROUTINE TRANSPIRATION
C
C
C--------SUBROUTINE CELL_AVERAGE
      SUBROUTINE CELL_AVERAGE( Depth, Theta, Cellflux, Celltheta, 
     +                         Celldelst, Nuzc, Nuzr, Il, Celtop, H, 
     +                         Iret, Finfact, Thr, land, iss )
C     ******************************************************************
C     AVEARGE WATER CONTENT AND FLUX FOR MT3DMS
C     ******************************************************************
      USE GLOBAL,       ONLY: NLAY, NROW, NCOL, BOT, TOP !, IOUT
      USE GWFBASMODULE, ONLY: DELT
      USE GWFUZFMODULE, ONLY: NWAV, CLOSEZERO, IUZFBND, NWAVST,
     +                        GRIDSTOR, GRIDET, IUZFOPT, ZEROD9 !, RTSOLUTE
      IMPLICIT NONE
C     ------------------------------------------------------------------
C     SPECIFICATIONS:
C     ------------------------------------------------------------------
C     ARGUMENTS
C     ------------------------------------------------------------------
      INTEGER Il, Nuzc, Nuzr, land, iss
      DOUBLE PRECISION Depth(NWAV), Theta(NWAV)
      DOUBLE PRECISION Celltheta(NWAV),Cellflux(NWAV),Celldelst(NWAV)
      DOUBLE PRECISION Celtop, H, Thr
      REAL Finfact
C     ------------------------------------------------------------------
C     LOCAL VARIABLES
C     ------------------------------------------------------------------
      DOUBLE PRECISION fm, avwat, delstor
      DOUBLE PRECISION totalwc, ghdif, depthinc, depthsave
      INTEGER kknt, jj, jk, j, iset, nwavm1, iret, kkntm1, Nwv
      integer :: node, node2
C     ------------------------------------------------------------------
C
C65-----TOTAL WATER CONTENT AND FLUX OVER SPECIFIED DEPTH.
!        IF ( Il.GT.0 ) THEN
          ghdif = celtop - H
          totalwc = 0.0D0
          iset = 1
          iret = 0
          delstor = 0.0D0
          depthsave = 0.0D0
          Cellflux(land) = finfact
          DO kknt =land, NLAY
            node = (kknt-1)*NROW*NCOL + (Nuzr-1)*NCOL + Nuzc
            IF ( IUZFBND(Node).GT.0 .AND. IUZFOPT.GT.0 ) THEN
              Nwv = NWAVST(Node)
              kkntm1 = kknt - 1
              IF ( kknt==land ) THEN
                depthinc = celtop - BOT(node)
              ELSE
                node2 = (kkntm1-1)*NROW*NCOL + (Nuzr-1)*NCOL + Nuzc
                depthinc = TOP(node2) - BOT(node)
              END IF
              IF (depthinc.GT.CLOSEZERO ) THEN         
                IF ( depthsave-ghdif.LT.CLOSEZERO ) THEN
                  depthsave = depthsave + depthinc
                  IF ( depthsave.GE.ghdif ) THEN
                    depthinc = depthinc - (depthsave-ghdif)
                    depthsave = ghdif                
                  END IF
                  IF ( depthinc.GT.CLOSEZERO ) THEN
                    fm = 0.0D0
                    jj = 0
                    jk = iset + Nwv - 1
                    nwavm1 = jk - 1
                    DO WHILE ( jk.GT.iset-1 )
                      IF ( Depth(jk)-depthsave.LT. -ZEROD9 ) jj = jk
                        jk = jk - 1
                    END DO
                    IF ( jj.GT.iset ) THEN
                      fm = fm + (Theta(jj-1)-thr)
     +                     *(depthsave-Depth(jj))
                      DO j = jj, nwavm1
                        fm = fm + (Theta(j)-thr)
     +                       *(Depth(j)-Depth(j+1))
                      END DO
                      fm = fm + (Theta(Nwv)-thr)
     +                     *Depth(Nwv)
                    ELSE
                      fm = fm + (Theta(Nwv)-thr)*depthsave
                    END IF
                    avwat = fm-totalwc
                    IF ( iss.EQ.0 )THEN
                      delstor = (avwat-GRIDSTOR(node))
! An increase in storage is negative for MT3D
                      Celldelst(kknt) = -delstor/DELT
                      Cellflux(kknt+1) = Cellflux(kknt)-delstor/DELT - 
     +                               GRIDET(node)/DELT
                      IF(Cellflux(kknt+1).LT.0.0) Cellflux(kknt+1) = 0.0
                    ELSE
                      Celldelst(kknt) = 0.0D0
                      Cellflux(kknt+1) = Cellflux(kknt)
                    END IF
                    GRIDSTOR(node) = avwat
                    totalwc = fm
                    Celltheta(kknt) = thr + avwat/depthinc
                    iret = kknt
                  ELSE
                    GRIDSTOR(node) = 0.0
                    Celltheta(kknt) = 0.0
                    Celldelst(kknt) = 0.0
                    Cellflux(kknt)= 0.0
                    GRIDET(node) = 0.0
                  END IF
                END IF
              ELSE
                GRIDSTOR(node) = 0.0
                Celltheta(kknt) = 0.0
                Celldelst(kknt) = 0.0
                Cellflux(kknt)= 0.0
                GRIDET(node) = 0.0
                Cellflux(kknt+1) = finfact
              END IF
            END IF
          END DO
 !       END IF
C
      END SUBROUTINE CELL_AVERAGE
!
      SUBROUTINE INITARRAY(N,Val,A)
      ! Arguments
      INTEGER, INTENT(IN) :: N
      REAL, INTENT(IN) :: Val
      REAL, DIMENSION(N), INTENT(OUT) :: A
      !**********************
      A = Val
      END SUBROUTINE INITARRAY
!      
      DOUBLE PRECISION FUNCTION Rate_ET_Z(FACTOR,FKTHO,HROOT,H,ROOT)
      ! Arguments
      DOUBLE PRECISION FKTHO,HROOT,H,FACTOR,ROOT
      Rate_ET_Z = ROOT*FACTOR*FKTHO*(H-HROOT)
      IF ( Rate_ET_Z.LT.0.0d0 ) Rate_ET_Z = 0.0d0
      RETURN
      END FUNCTION Rate_ET_Z
!
      DOUBLE PRECISION FUNCTION CAPH(THTR,THO,THSAT,HA,EPS)
      USE GWFUZFMODULE, ONLY: ZEROD15
! Arguments
      DOUBLE PRECISION THTR,THO,LAMBDA,STAR,HA
      REAL THSAT,EPS
      !**********************
      STAR = (THO-THTR)/(THSAT-THTR) 
      LAMBDA = 2.0d0/(EPS-3.0d0)   
      CAPH=0.0d0
      IF ( STAR.GT.ZEROD15 ) THEN
        IF ( THO-THSAT.LT.ZEROD15 ) CAPH = HA*STAR**(-1.0d0/LAMBDA)
      END IF 
      END FUNCTION CAPH
C
      SUBROUTINE UZGAGE(IOUT, In)
      USE GLOBAL,       ONLY: NROW, NCOL
      USE GWFUZFMODULE
      IMPLICIT NONE
      INTEGER, intent(in) :: IOUT, In
      integer :: igage, iuzrow, iuzcol, igunit, iuzopt, iuzlay,
     +           icheck, l !, node
C
        WRITE (IOUT, 9019)
 9019   FORMAT (1X/, 'UNSATURATED FLOW RESULTS WILL BE PRINTED TO ', 
     +          'SEPARATE FILES FOR SELECTED MODEL CELLS, AND ', 
     +          'TIME STEPS AS DEFINED BY OUTPUT CONTROL PACKAGE ', 
     +          //, 'SELECTED MODEL CELLS ARE: '/' ROW NUMBER ', 
     +          ' COLUMN NUMBER  FORTRAN UNIT NUMBER  ', 
     +          'OUTPUT OPTION'//)

        igage = 1
        DO WHILE ( igage.LE.NUZGAG )
          READ (In, *) IUZLIST(1, igage) 
          IF( IUZLIST(1, igage) .GE. 0 ) THEN 
            BACKSPACE In
            READ (In, *) (IUZLIST(l, igage), l=1, 4)
          ELSE
            IUZLIST(3, igage) = -1*IUZLIST(1, igage)
            IUZLIST(4, igage) = 4  
            IUZLIST(1, igage) = 0
            IUZLIST(2, igage) = 0            
          END IF

          iuzrow = IUZLIST(1, igage)
          iuzrow = IUZLIST(2, igage)
          IF (iuzcol.GT.0 .AND. iuzrow.GT.0 ) THEN
            icheck = IUZFBND(iuzrow*iuzrow)
          ELSE
            icheck = 0
          END IF
          IF ( IUZLIST(4, igage).EQ.3 .AND. icheck.LE.0 ) THEN
            WRITE (IOUT,*) '**WARNING** Printing of water content ',
     +                     'profiles is not possible when IUZFOPT <= 0.'
            WRITE (IOUT,*) 'Removing gage',igage
            igage = igage - 1
            NUZGAG = NUZGAG - 1
          ELSE
            WRITE (IOUT, 9020) (IUZLIST(l, igage), l=1, 4)
 9020       FORMAT (1X, I7, 7X, I7, 12X, I7, 11X, I7)
C
C22-----DETERMINE IF ROW AND COLUMN NUMBERS ARE IN ACTIVE AREA OF
C        UNSATURATED FLOW.
            IF ( IUZLIST(4, igage) .LT. 4 ) THEN
              IF ( iuzrow.LT.1 .OR. iuzrow.GT.NROW) THEN
                WRITE (IOUT, 9021) iuzrow, igage
 9021           FORMAT (1X/, ' WARNING--- ROW NUMBER ', I0,  
     +                  ' FOR RECORD ', I0, ' IS NOT A VALID NUMBER', 
     +                  ' NO OUTPUT WILL BE PRINTED TO THIS FILE'/)
                IUZLIST(3, igage) = 0
              END IF
              IF ( iuzcol.LT.1 .OR. iuzcol.GT.NCOL ) THEN
                WRITE (IOUT, 9022) iuzcol, igage
 9022           FORMAT (1X/, ' WARNING--- COLUMN NUMBER ', I0, 
     +                  ' FOR RECORD ', I0, ' IS NOT A VALID NUMBER', 
     +                  ' NO OUTPUT WILL BE PRINTED TO THIS FILE'/)
                IUZLIST(3, igage) = 0
              END IF
              IF ( icheck.EQ.0 ) THEN
                WRITE (IOUT, 9023) igage
 9023         FORMAT (1X/, ' WARNING--- RECORD ', I7, ' IS NOT IN ', 
     +              'ACTIVE AREA OF UNSATURATED FLOW; ', 
     +              ' NO OUTPUT WILL BE PRINTED TO THIS FILE'/)
                IUZLIST(3, igage) = 0
              END IF
            END IF
          END IF
          igage = igage + 1
        END DO
C
C23-----WRITE HEADER FILES FOR CELLS WITH SELECTED OUTPUT.
        DO igage = 1, NUZGAG
          iuzrow = IUZLIST(1, igage)
          iuzcol = IUZLIST(2, igage)
          igunit = IUZLIST(3, igage)
          iuzopt = IUZLIST(4, igage)
!          node = (iuzrow-1)*NCOL + iuzcol
          iuzlay = 1
!          IF ( iuzcol.GT.0 ) iuzlay = IUZFBND(node)
!          node = (iuzlay-1)*NROW*NCOL + (iuzrow-1)*NCOL + iuzcol
          IF (igunit .GT. 0) THEN
C
C24----GET VARIABLE OUTTYPE.
            SELECT CASE (iuzopt)
C
C25-----PRINT HEADER WHEN WRITING ONLY VOLUMES.
            CASE (1)
              WRITE (igunit, 9024) igage, iuzrow, iuzcol, iuzlay
C
C26-----PRINT HEADER WHEN WRITING VOLUMES AND RATES.
            CASE (2)
              WRITE (igunit, 9025) igage, iuzrow, iuzcol, iuzlay
C
C27-----PRINT HEADER FOR UNSATURATED-ZONE MOISTURE PROFILES
            CASE (3)
              WRITE (igunit, 9026) igage, iuzrow, iuzcol, iuzlay
            CASE (4)
              WRITE (igunit, 9027)
            END SELECT
          END IF
        END DO
C
C28-----FORMATS
 9024 FORMAT (1X,'"LOCATION OF SPECIFIED CELL FOR PRINTING VOLUMES ', 
     +        'IN UNSATURATED ZONE: GAGE ', I7, ' ROW, COLUMN ', I7, 
     +        ',', I7, ' INITIAL LAYER ASSIGMENT ', I7,'"', /1X,
     +        '"DATA:  LAYER             TIME        GW-HEAD   ', 
     +        'UZ-THICKNESS CUM.-APL.-INF.   CUM.-INFILT.     CUM.-', 
     +        'RECH.    TOTAL-STOR.   STOR.-CHANGE    SURF.-LEAK. "')
 9025 FORMAT (1X,'"LOCATION OF SPECIFIED CELL FOR PRINTING VOLUMES ', 
     +      'AND RATES IN UNSATURATED ZONE: GAGE ', I7, 
     +      ' ROW, COLUMN ', I7, ',', I7, ' INITIAL LAYER ASSIGMENT ',
     +      I4,'"', /1X, '"DATA:  LAYER             TIME        ',
     +      'GW-HEAD   UZ-THICKNESS CUM.-APL.-INF.   CUM.-INFILT.   ', 
     +      '  CUM.-RECH.    TOTAL-STOR.   STOR.-CHANGE    SURF.-LEAK.',
     +      ' APL.-INF.-RATE    INFIL.-RATE     RECH.-RATE     ',
     +      'STOR.-RATE     SEEP.-RATE "', /)
 9026 FORMAT (1X,'"LOCATION OF SPECIFIED CELL FOR PRINTING VOLUMES ', 
     +        'IN UNSATURATED ZONE: GAGE ', I7, ' ROW, COLUMN ', I7, 
     +        ',', I7, ' INITIAL LAYER ASSIGMENT ', I0,'"', /1X, 
     +        '"DATA:  LAYER             TIME        GW-HEAD   ',
     +        'UZ-THICKNESS          DEPTH    WATER-CONT. "', /)
 9027 FORMAT (1X,'"UNSATURATED MASS BALANCE COMPONENTS FOR ENTIRE ',  
     +        'MODEL "',/1X,'"DATA:            TIME   APPLIED-INFIL.',
     +        '          RUNOFF   ACTUAL-INFIL.   SURFACE-LEAK.',
     +        '           UZ-ET           GW-ET',
     +        '   UZSTOR-CHANGE        RECHARGE "',/)
C
      END SUBROUTINE UZGAGE
C
C
      SUBROUTINE UZGAGE_UNSTR(IOUT, In)
      USE GWFUZFMODULE
      IMPLICIT NONE
      INTEGER :: IOUT, In
      integer :: igage, iuzcell, igunit, iuzopt, iuzlay,
     +           icheck, l

        WRITE (IOUT, 9019)
 9019   FORMAT (1X/, 'UNSATURATED FLOW RESULTS WILL BE PRINTED TO ', 
     +          'SEPARATE FILES FOR SELECTED MODEL CELLS, AND ', 
     +          'TIME STEPS AS DEFINED BY OUTPUT CONTROL PACKAGE ', 
     +          //, 'SELECTED MODEL CELLS ARE: '/' ROW NUMBER ', 
     +          ' COLUMN NUMBER  FORTRAN UNIT NUMBER  ', 
     +          'OUTPUT OPTION'//)

        igage = 1
        DO WHILE ( igage.LE.NUZGAG )
          READ (In, *) IUZLIST(1, igage) 
          IF( IUZLIST(1, igage) .GE. 0 ) THEN 
            BACKSPACE In
            READ (In, *) (IUZLIST(l, igage), l = 2, 4)
            IUZLIST(1, igage) = 0
          ELSE
            IUZLIST(3, igage) = -1*IUZLIST(1, igage)
            IUZLIST(4, igage) = 4  
            IUZLIST(1, igage) = 0
            IUZLIST(2, igage) = 0            
          END IF

          iuzcell = IUZLIST(2, igage)
          IF (iuzcell .GT. 0 .AND. iuzcell .LE. MXNDUZF) THEN
            icheck = IUZFBND(iuzcell)
          ELSE
            icheck = 0
          END IF

          IF ( IUZLIST(4, igage).EQ.3 .AND. icheck.LE.0 ) THEN
            WRITE (IOUT,*) '**WARNING** Printing of water content ',
     +                     'profiles is not possible when IUZFOPT <= 0.'
            WRITE (IOUT,*) 'Removing gage',igage
            igage = igage - 1
            NUZGAG = NUZGAG - 1
          ELSE
            WRITE (IOUT, 9020) (IUZLIST(l, igage), l = 2, 4)
 9020       FORMAT (1X, 7X, I7, 12X, I7, 11X, I7)
C
C22-----DETERMINE IF CELL IS IN ACTIVE AREA OF
C        UNSATURATED FLOW.
            IF ( IUZLIST(4, igage) .LT. 4 ) THEN
              IF (iuzcell .LT. 1 .OR. iuzcell .GT. MXNDUZF) THEN
                WRITE (IOUT, 9021) iuzcell, igage
 9021           FORMAT (1X/, ' WARNING--- CELL NUMBER ', I0,
     +                  ' NO OUTPUT WILL BE PRINTED TO THIS FILE'/)
                IUZLIST(3, igage) = 0
              END IF
              IF (icheck .EQ. 0) THEN
                WRITE (IOUT, 9023) igage
 9023           FORMAT (1X/, 'WARNING--- RECORD ', I7, ' IS NOT IN ', 
     +                  'ACTIVE AREA OF UNSATURATED FLOW; ', 
     +                  ' NO OUTPUT WILL BE PRINTED TO THIS FILE'/)
                IUZLIST(3, igage) = 0
              END IF
            END IF
          END IF
          igage = igage + 1
        END DO
C
C23-----WRITE HEADER FILES FOR CELLS WITH SELECTED OUTPUT.
        DO igage = 1, NUZGAG
          iuzcell = IUZLIST(2, igage)
          igunit = IUZLIST(3, igage)
          iuzopt = IUZLIST(4, igage)
          IF (igunit .GT. 0) THEN
C
C24----GET VARIABLE OUTTYPE.
            SELECT CASE (iuzopt)
C
C25-----PRINT HEADER WHEN WRITING ONLY VOLUMES.
            CASE (1)
              WRITE (igunit, 9024) igage, iuzcell
C
C26-----PRINT HEADER WHEN WRITING VOLUMES AND RATES.
            CASE (2)
              WRITE (igunit, 9025) igage, iuzcell
C
C27-----PRINT HEADER FOR UNSATURATED-ZONE MOISTURE PROFILES
            CASE (3)
              WRITE (igunit, 9026) igage, iuzcell
            CASE (4)
              WRITE (igunit, 9027)
            END SELECT
          END IF
        END DO
C
C28-----FORMATS
 9024 FORMAT (1X,'"LOCATION OF SPECIFIED CELL FOR PRINTING VOLUMES ', 
     +        'IN UNSATURATED ZONE: GAGE ', I7, ' CELL ', I7, 
     +        '"DATA:  LAYER             TIME        GW-HEAD   ', 
     +        'UZ-THICKNESS CUM.-APL.-INF.   CUM.-INFILT.     CUM.-', 
     +        'RECH.    TOTAL-STOR.   STOR.-CHANGE    SURF.-LEAK. "')
 9025 FORMAT (1X,'"LOCATION OF SPECIFIED CELL FOR PRINTING VOLUMES ', 
     +      'AND RATES IN UNSATURATED ZONE: GAGE ', I7, 
     +      ' CELL ', I7, /1X, '"DATA:  LAYER             TIME        ',
     +      'GW-HEAD   UZ-THICKNESS CUM.-APL.-INF.   CUM.-INFILT.   ', 
     +      '  CUM.-RECH.    TOTAL-STOR.   STOR.-CHANGE    SURF.-LEAK.',
     +      ' APL.-INF.-RATE    INFIL.-RATE     RECH.-RATE     ',
     +      'STOR.-RATE     SEEP.-RATE "', /)
 9026 FORMAT (1X,'"LOCATION OF SPECIFIED CELL FOR PRINTING VOLUMES ', 
     +        'IN UNSATURATED ZONE: GAGE ', I7, ' CELL ', I7, /1X, 
     +        '"DATA:  LAYER             TIME        GW-HEAD   ',
     +        'UZ-THICKNESS          DEPTH    WATER-CONT. "', /)
 9027 FORMAT (1X,'"UNSATURATED MASS BALANCE COMPONENTS FOR ENTIRE ',  
     +        'MODEL "',/1X,'"DATA:            TIME   APPLIED-INFIL.',
     +        '          RUNOFF   ACTUAL-INFIL.   SURFACE-LEAK.',
     +        '           UZ-ET           GW-ET',
     +        '   UZSTOR-CHANGE        RECHARGE "',/)
C
      END SUBROUTINE UZGAGE_UNSTR
C
C----------------------------------------------
      subroutine FIRST_ACTIVE_BELOW3(N)
C     ******************************************************************
C     FIND FIRST ACTIVE NODE BELOW NODE N
C     ******************************************************************
C
C        SPECIFICATIONS:
C     ------------------------------------------------------------------
      USE GLOBAL,      ONLY:IBOUND,IA,JA,JAS,NODLAY,IVC,IVSD,NODES
      integer :: JJ, N, II, IIS, NNDLAY
C----------------------------------------------
      IF(IVSD.EQ.-1 .AND. NODES.GT.NODLAY(1))THEN
C-------VERTICALLY ADJACENT NODE BELOW IS N + NNDLAY
        NNDLAY = NODLAY(1)
3       CONTINUE
        JJ = N + NNDLAY
! if deepest layer then return original value for N
        if(jj.gt.nodes) go to 2
        IF(IBOUND(JJ).NE.0)THEN ! on const head node is ok (no effect)
          N = JJ
          GO TO 2
        ELSE
          N = JJ
          GO TO 3
        ENDIF
2       CONTINUE
      ELSE
C-------FIND VERTICALLY ADJACENT NODE BELOW
4       CONTINUE
        DO II = IA(N)+1,IA(N+1)-1
          JJ = JA(II)
          IIS = JAS(II)
          IF(IVC(IIS).EQ.1.AND.JJ.GT.N)THEN !VERTICAL DIRECTION DOWN
            IF(IBOUND(JJ).NE.0)THEN ! on const head node is ok (no effect)
              N = JJ
              GO TO 5
            ELSE
              N = JJ
              GO TO 4
            ENDIF
          ENDIF
        ENDDO
5       CONTINUE
      ENDIF
C
C------RETURN
      RETURN
      END

! ----------------------------------------------------------------------
C-------SUBROUTINE GWF2UZF7DAu1
      SUBROUTINE GWF2UZF7DAu1()
C    Deallocate UZF DATA. 
      USE GWFUZFMODULE
C     ------------------------------------------------------------------
C     ARGUMENTS
C     ------------------------------------------------------------------
C
C     ------------------------------------------------------------------
      DEALLOCATE (MORE)
      DEALLOCATE (CHECKTIME)
      DEALLOCATE (LAYNUM)
      DEALLOCATE (NUZTOP)
      DEALLOCATE (IUZFOPT)
      DEALLOCATE (IRUNFLG)
      DEALLOCATE (IETFLG)
      DEALLOCATE (IUZM)
      DEALLOCATE (IUZFCB1)
      DEALLOCATE (IUZFCB2)
      DEALLOCATE (IUZFB22)
      DEALLOCATE (IUZFB11)
      DEALLOCATE (NTRAIL)
      DEALLOCATE (ETOPT)
      DEALLOCATE (NWAV)
      DEALLOCATE (NSETS)
      DEALLOCATE (IGSFLOW)
      DEALLOCATE (NUZGAG)
      DEALLOCATE (NUZGAGAR)
      DEALLOCATE (NUZCL)
      DEALLOCATE (NUZRW)
      DEALLOCATE (ITRLSTH)
      DEALLOCATE (IRUNBND)
      DEALLOCATE (IUZFBND)
      DEALLOCATE (IUZLIST)
      DEALLOCATE (NWAVST)
      DEALLOCATE (IUZHOLD)
      DEALLOCATE (LTRLIT)
      DEALLOCATE (LTRLST)
      DEALLOCATE (ITRLIT)
      DEALLOCATE (ITRLST)
      DEALLOCATE (FBINS)
      DEALLOCATE (SEEPOUT)
      DEALLOCATE (EXCESPP)
      DEALLOCATE (VKS)
      DEALLOCATE (EPS)
      DEALLOCATE (THTS)
      DEALLOCATE (THTI)
      DEALLOCATE (PETRATE)
      DEALLOCATE (ROOTDPTH)
      DEALLOCATE (WCWILT)
      DEALLOCATE (FINF)
      DEALLOCATE (DELSTOR)
      DEALLOCATE (UZOLSFLX)
      DEALLOCATE (HLDUZF)
      DEALLOCATE (UZFETOUT)
      DEALLOCATE (GWET)
      DEALLOCATE (UZTOTBAL)
      DEALLOCATE (CUMUZVOL)
      DEALLOCATE (UZTSRAT)
      DEALLOCATE (THTR)
      DEALLOCATE (UZFLWT)
      DEALLOCATE (UZSTOR)
      DEALLOCATE (UZDPIT)
      DEALLOCATE (UZDPST)
      DEALLOCATE (UZTHIT)
      DEALLOCATE (UZTHST)
      DEALLOCATE (UZSPIT)
      DEALLOCATE (UZSPST)
      DEALLOCATE (UZFLIT)
      DEALLOCATE (UZFLST)
      DEALLOCATE (REJ_INF)
      DEALLOCATE (RTSOLUTE)
      DEALLOCATE (GRIDSTOR)
      DEALLOCATE (FNETEXFIL1) 
      DEALLOCATE (FNETEXFIL2)
      DEALLOCATE (TIMEPRINT)
      DEALLOCATE (NUMCELLS)
      DEALLOCATE (TOTCELLS)
      DEALLOCATE (Iseepsupress) 
      DEALLOCATE (IPRCNT)  
      DEALLOCATE (ITHTIFLG)
      DEALLOCATE (ITHTRFLG)
      DEALLOCATE (IETBUD) 
      DEALLOCATE (CUMGWET)
      DEALLOCATE (INETFLUX)
      DEALLOCATE (Ireadsurfk)
      DEALLOCATE (Isurfkreject)
      DEALLOCATE (UNITRECH)
      DEALLOCATE (UNITDIS)
      DEALLOCATE (ISEEPREJECT)
      DEALLOCATE (SMOOTHET)
      DEALLOCATE (FINFSAVE)
      DEALLOCATE (Isavefinf)
      DEALLOCATE (ETOFH_FLAG)
      DEALLOCATE (UZFRESTART)
      DEALLOCATE (LANDLAYER)
      DEALLOCATE (AIR_ENTRY)
      DEALLOCATE (H_ROOT)
      DEALLOCATE (ROOTACT)
      DEALLOCATE (TEMP)
      DEALLOCATE (ITEMP)
      DEALLOCATE (USGCELL)
      DEALLOCATE (LAYNUMS)
      DEALLOCATE (MAXCELL)
C
      END SUBROUTINE GWF2UZF7DAu1