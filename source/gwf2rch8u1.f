      MODULE GWFRCHMODULE
        INTEGER, SAVE, POINTER                 ::NRCHOP,IRCHCB,MXNDRCH
        INTEGER,SAVE, POINTER ::NPRCH,IRCHPF,INIRCH,NIRCH,mxznrch,ISELEV
        INTEGER, SAVE,POINTER::IPONDOPT,IRTSOPT,IRTSRD,INRTS,ICONCRCHOPT
        REAL,    SAVE,   DIMENSION(:),  ALLOCATABLE ::RECH,SELEV,RECHSV
        REAL,    SAVE,   DIMENSION(:),  ALLOCATABLE ::GWDIS  ! Added 1/1/2026
        INTEGER, SAVE,   DIMENSION(:),  ALLOCATABLE ::IRCH,iznrch
        REAL,    SAVE,   DIMENSION(:),  ALLOCATABLE ::rtsrch
        REAL,    SAVE,   DIMENSION(:),  ALLOCATABLE      ::RCHF
        REAL,    SAVE,   DIMENSION(:,:),  ALLOCATABLE      ::RCHCONC  !DIMENSION NEQS,NCONCRCH
        INTEGER, SAVE,   DIMENSION(:),  ALLOCATABLE ::IRCHCONC     !DIMENSION MCOMP
        DOUBLE PRECISION, SAVE, POINTER :: tstartrch,tendrch,factrrch,
     1        TIMRCH
       END MODULE GWFRCHMODULE


      SUBROUTINE GWF2RCH8U1AR(IN,INBCT)
C     ******************************************************************
C     ALLOCATE ARRAY STORAGE FOR RECHARGE
C     ******************************************************************
C
C        SPECIFICATIONS:
C     ------------------------------------------------------------------
      USE GLOBAL,      ONLY:IOUT,IFREFM,NODLAY,IUNSTR
      USE GWFBASMODULE, ONLY: IATS
      USE GWFRCHMODULE,ONLY:NRCHOP,IRCHCB,NPRCH,IRCHPF,RECH,IRCH,
     1  MXNDRCH,INIRCH,NIRCH,SELEV,iznrch,mxznrch,ISELEV,IPONDOPT,
     1  IRTSOPT,ICONCRCHOPT,INRTS,TIMRCH,IRTSRD,RECHSV,RCHF,
     1  RCHCONC,IRCHCONC,ICONCRCHOPT,GWDIS
      USE GWTBCTMODULE, ONLY: MCOMPT
C
      IMPLICIT NONE ! Added for explicit typing [1]
      INTEGER, INTENT(IN) :: IN, INBCT
      INTEGER :: LLOC,ISTART,ISTOP,N,ICONCRCH,II,I,INOC,INSELEV,K
      REAL :: R
      CHARACTER*400 LINE
      CHARACTER*4 PTYP
C     ------------------------------------------------------------------
C
C1-------ALLOCATE SCALAR VARIABLES.
      ALLOCATE(NRCHOP,IRCHCB,MXNDRCH)
      ALLOCATE(NPRCH,IRCHPF,INIRCH,NIRCH)
      ALLOCATE(INRTS,TIMRCH,IRTSRD)
      IRTSRD=0
C
C2------IDENTIFY PACKAGE.
      IRCHPF=0
      WRITE(IOUT,1)IN
    1 FORMAT(1X,/1X,'RCH -- RECHARGE PACKAGE, VERSION 8, 02/01/2026',
     1' (MERGED) INPUT READ FROM UNIT ',I4)
C
C3------READ NRCHOP AND IRCHCB.
      CALL URDCOM(IN,IOUT,LINE)
      CALL UPARARRAL(IN,IOUT,LINE,NPRCH)
      IF(IFREFM.EQ.0) THEN
         READ(LINE,'(2I10)') NRCHOP,IRCHCB
      ELSE
         LLOC=1
         CALL URWORD(LINE,LLOC,ISTART,ISTOP,2,NRCHOP,R,IOUT,IN)
         CALL URWORD(LINE,LLOC,ISTART,ISTOP,2,IRCHCB,R,IOUT,IN)
      END IF
C
C3B------READ KEYWORD OPTIONS SEEPELEV, RTS AND RECHARGE CONC.
      ALLOCATE(IPONDOPT,IRTSOPT,ICONCRCHOPT)
      IPONDOPT=0
      IRTSOPT=0
      ICONCRCHOPT=0
      LLOC=1
   10 CALL URWORD(LINE,LLOC,ISTART,ISTOP,1,N,R,IOUT,IN)
C3B1------FOR SEEPAGE-FACE ELEVATION
      IF(LINE(ISTART:ISTOP).EQ.'SEEPELEV') THEN
        WRITE(IOUT,13)
   13   FORMAT(1X,'SEEPAGE-FACE ELEVATIONS WILL BE READ.',
     1      '  VARIABLE INSELEV REQUIRED IN RECORD 5.')
        IPONDOPT = 1
      END IF
C3B2------FOR RTS
      IF(LINE(ISTART:ISTOP).EQ.'RTS') THEN
C3B2A-----CHECK TO SEE IF ATS IS ON. OR ELSE WRITE WARNING AND STOP
        IF(IATS.EQ.0)THEN
          WRITE(IOUT,15)
          STOP
        ENDIF
15      FORMAT(1X,'TRANSIENT RECHARGE NEEDS ADAPTIVE TIME-STEPPING.',
     1     'STOPPING')
C3B2B------SET OPTION, AND READ MAXIMUM NUMBER OF ZONES OF TRANSIENT RCH.
        ALLOCATE(MXZNRCH)
        CALL URWORD(LINE,LLOC,ISTART,ISTOP,2,MXZNRCH,R,IOUT,INOC)
        WRITE(IOUT,14)MXZNRCH
   14   FORMAT(1X,'TRANSIENT RECHARGE FILE WITH',I8,' ZONES WILL BE',
     1      ' READ. RECHARGE ZONE INDICES WILL BE READ FROM RCH FILE.'
     2         /1X,107('-'))
        IRTSOPT = 1
      END IF
C3BC------FOR CONCENTRATION OF RECHARGE
      IF(LINE(ISTART:ISTOP).EQ.'CONCENTRATION' .OR.
     1   LINE(ISTART:ISTOP).EQ.'CONC' ) THEN
        WRITE(IOUT,16)
   16   FORMAT(1X,'SPECIES CONCENTRATION WILL BE READ.',
     1      '  ARRAY IRCHCONC REQUIRED TO INDICATE SPECIES')
        ICONCRCHOPT = 1
      END IF
      IF(LLOC.LT.200) GO TO 10
C3C------READ NUMBER OF RECHARGE NODES IF UNSTRUCTURED AND NRCHOP=2
      IF(IUNSTR.EQ.1.AND.NRCHOP.EQ.2)THEN
        READ(IN,*) MXNDRCH
      ELSE
        MXNDRCH = NODLAY(1)
      ENDIF
C3D-----ALLOCATE ZONAL ARRAY
        IF(IRTSOPT.EQ.1)THEN
          ALLOCATE(iznrch(mxndrch))
        ELSE
          ALLOCATE(iznrch(1))
        ENDIF
C3D-----ALLOCATE CONCENTRATION ARRAY
        IF(ICONCRCHOPT.GT.0)THEN
          ALLOCATE(IRCHCONC(MCOMPT))
C3D1------READ INDEX ARRAY FOR COMPONENTS WHOSE CONC IS READ
          READ(IN,*)(IRCHCONC(I),I=1,MCOMPT)
          ICONCRCH = 0
          DO II=1,MCOMPT
            ICONCRCH = ICONCRCH + IRCHCONC(II)
          ENDDO
          ALLOCATE(RCHCONC(mxndrch,ICONCRCH))
C3D1------READ ARRAY OF COMPONENT NUMBERS
        ELSE
          ALLOCATE(IRCHCONC(1))
          ALLOCATE(RCHCONC(1,1))
        ENDIF
C
C4------CHECK TO SEE THAT OPTION IS LEGAL.
      IF(NRCHOP.LT.1.OR.NRCHOP.GT.3) THEN
        WRITE(IOUT,8) NRCHOP
    8   FORMAT(1X,'ILLEGAL RECHARGE OPTION CODE (NRCHOP = ',I5,
     &       ') -- SIMULATION ABORTING')
        CALL USTOP(' ')
      END IF
C
C5------OPTION IS LEGAL -- PRINT OPTION CODE.
      IF(NRCHOP.EQ.1) WRITE(IOUT,201)
  201 FORMAT(1X,'OPTION 1 -- RECHARGE TO TOP LAYER')
      IF(NRCHOP.EQ.2) WRITE(IOUT,202)
  202 FORMAT(1X,'OPTION 2 -- RECHARGE TO ONE SPECIFIED NODE IN EACH',
     1     ' VERTICAL COLUMN')
      IF(NRCHOP.EQ.3) WRITE(IOUT,203)
  203 FORMAT(1X,'OPTION 3 -- RECHARGE TO HIGHEST ACTIVE NODE IN',
     1     ' EACH VERTICAL COLUMN')
C
C6------IF CELL-BY-CELL FLOWS ARE TO BE SAVED, THEN PRINT UNIT NUMBER.
      IF(IRCHCB.GT.0) WRITE(IOUT,204) IRCHCB
  204 FORMAT(1X,'CELL-BY-CELL FLOWS WILL BE SAVED ON UNIT ',I4)
C
C7------ALLOCATE SPACE FOR THE RECHARGE (RECH) AND INDICATOR (IRCH)
C7------ARRAYS.
      ALLOCATE (RECH(MXNDRCH))
      ALLOCATE (IRCH(MXNDRCH))
C8------IF TRANSPORT IS ACTIVE THEN ALLOCATE ARRAY TO STORE FLUXES
      IF(INBCT.GT.0)THEN
        ALLOCATE (RCHF(MXNDRCH))
      ENDIF
C--------ALLOCATE SPACE TO SAVE SEEPAGE-FACE INFORMATION
      ALLOCATE (ISELEV)
      ISELEV = 0
      INSELEV = 0
      ALLOCATE (GWDIS(MXNDRCH))
      GWDIS = 0.0
      IF (IPONDOPT.GT.0) THEN
        ALLOCATE(SELEV(mxndrch))
        SELEV = 1.0E20
      ELSE
          ALLOCATE(SELEV(1))
      ENDIF
C---------ALLOCATE SPACE TO SAVE ORIGINAL RECH ARRAY FROM STRESS PERIODS
      IF(IRTSOPT.GT.0)THEN
        ALLOCATE (RECHSV(MXNDRCH))
      ELSE
        ALLOCATE (RECHSV(1))
      ENDIF
C
C8------READ NAMED PARAMETERS
      WRITE(IOUT,5) NPRCH
    5 FORMAT(1X,//1X,I5,' Recharge parameters')
      IF(NPRCH.GT.0) THEN
         DO 20 K=1,NPRCH
         CALL UPARARRRP(IN,IOUT,N,0,PTYP,1,1,0)
         IF(PTYP.NE.'RCH') THEN
            WRITE(IOUT,7)
    7       FORMAT(1X,'Parameter type must be RCH')
            CALL USTOP(' ')
         END IF
   20    CONTINUE
      END IF
C
C9------RETURN
      RETURN
      END
      SUBROUTINE GWF2RCH8U1RP(IN,IURTS,KPER)
C     ******************************************************************
C     READ RECHARGE DATA FOR STRESS PERIOD
C     ******************************************************************
C
C        SPECIFICATIONS:
C     ------------------------------------------------------------------
      USE GLOBAL,      ONLY:IOUT,NCOL,NROW,NLAY,IFREFM,
     1  NODLAY,AREA,IUNSTR,NODES
      USE GWFRCHMODULE,ONLY:NRCHOP,NPRCH,IRCHPF,RECH,IRCH,INIRCH,NIRCH,
     *  SELEV,iznrch,mxznrch,ISELEV,IPONDOPT,IRTSOPT,RECHSV,ICONCRCHOPT,
     *  tstartrch,tendrch,factrrch,RTSRCH,INRTS,IRTSRD,TIMRCH,
     *  RCHCONC,IRCHCONC
      USE GWTBCTMODULE, ONLY: MCOMPT
      integer :: IN,IURTS,KPER
      REAL, DIMENSION(:,:),ALLOCATABLE  ::TEMP
      INTEGER, DIMENSION(:,:),ALLOCATABLE  ::ITEMP
      integer :: lloc, iniznrch, INCONC, ISTART, ISTOP, N
      integer :: INOC, INRECH, I, J, IR, IC, IFLAG, NN, INSELEV
      integer :: izr, ICONCRCH, II
      real :: R
C
      CHARACTER*24 ANAME(5)
      CHARACTER(LEN=200) line
C
      DATA ANAME(1) /'    RECHARGE LAYER INDEX'/
      DATA ANAME(2) /'                RECHARGE'/
      DATA ANAME(3) /'                   SELEV'/
      DATA ANAME(4) /'                  iznrch'/
      DATA ANAME(5) /'                    CONC'/
C     ------------------------------------------------------------------
      ALLOCATE (TEMP(NCOL,NROW))
      ALLOCATE (ITEMP(NCOL,NROW))
C2------IDENTIFY PACKAGE.
      WRITE(IOUT,1)IN
    1 FORMAT(1X,/1X,'RCH -- RECHARGE PACKAGE, VERSION 7, 5/2/2005',
     1' INPUT READ FROM UNIT ',I4)
C
C2------READ FLAGS SHOWING WHETHER DATA IS TO BE REUSED.
      lloc = 1
      iniznrch=0
      INSELEV=0
      INCONC=0
      CALL URDCOM(In, Iout, line)
C3------GET OPTIONS FIRST
   10 CALL URWORD(LINE,LLOC,ISTART,ISTOP,1,N,R,IOUT,IN)
      IF(LINE(ISTART:ISTOP).EQ.'INRCHZONES') THEN
C3B------READ KEYWORD OPTION FOR RTS ZONES TO BE READ.
        CALL URWORD(LINE,LLOC,ISTART,ISTOP,2,INIZNRCH,R,IOUT,INOC)
        WRITE(IOUT,14) INIZNRCH
14      FORMAT(/1X,'FLAG FOR INPUT OF RTS ZONES (INIZNRCH) = ',
     1        I8)
      ELSEIF(LINE(ISTART:ISTOP).EQ.'INSELEV') THEN
C3C------IS KEWORD OPTION FOR SEEPAGE ELEVATION TO BE READ
        CALL URWORD(LINE,LLOC,ISTART,ISTOP,2,INSELEV,R,IOUT,INOC)
        WRITE(IOUT,15) INSELEV
15      FORMAT(/1X,'FLAG FOR INPUT OF SEEPAGE ELEVATIONS (INSELEV) = ',
     1        I8)
       ELSEIF(LINE(ISTART:ISTOP).EQ.'INCONC') THEN
C3C------IS KEWORD OPTION FOR CONCENTRATION TO BE READ
        INCONC = 1
        WRITE(IOUT,16) INCONC
16      FORMAT(/1X,'FLAG FOR INPUT OF CONCENTRATIONS (INCONC) = ',
     1        I8)
      END IF
      IF(LLOC.LT.200) GO TO 10
      LLOC = 1
C3D------READ FLAGS
      IF(IFREFM.EQ.0)THEN
        IF(NRCHOP.EQ.2) THEN
          READ(LINE,'(2I10)') INRECH,INIRCH
        ELSE
          READ(LINE,'(I10)') INRECH
          INIRCH = NODLAY(1)
        ENDIF
      ELSE
        IF(NRCHOP.EQ.2) THEN
          CALL URWORD(line, lloc, istart, istop, 2, inrech, r, Iout, In)
          CALL URWORD(line, lloc, istart, istop, 2, inirch, r, Iout, In)
        ELSE
          CALL URWORD(line, lloc, istart, istop, 2, inrech, r, Iout, In)
          INIRCH = NODLAY(1)
        ENDIF
      END IF
      IF(INIRCH.GE.0) NIRCH = INIRCH
      IF(INSELEV.GE.0) ISELEV = INSELEV
C
C3------TEST INRECH TO SEE HOW TO DEFINE RECH.
      IF(INRECH.LT.0) THEN
C
C3A-----INRECH<0, SO REUSE RECHARGE ARRAY FROM LAST STRESS PERIOD.
        WRITE(IOUT,3)
    3   FORMAT(1X,/1X,'REUSING RECH FROM LAST STRESS PERIOD')
      ELSE
        IF(IUNSTR.EQ.0)THEN
C
C3B-----INRECH=>0, SO READ RECHARGE RATE.
          IF(NPRCH.EQ.0) THEN
C
C3B1--------THERE ARE NO PARAMETERS, SO READ RECH USING U2DREL.
            CALL U2DREL(TEMP,ANAME(2),NROW,NCOL,0,IN,IOUT)
          ELSE
C3B2--------DEFINE RECH USING PARAMETERS.  INRECH IS THE NUMBER OF
C3B2--------PARAMETERS TO USE THIS STRESS PERIOD.
            CALL PRESET('RCH')
            WRITE(IOUT,33)
   33       FORMAT(1X,///1X,
     1      'RECH array defined by the following parameters:')
            IF(INRECH.EQ.0) THEN
              WRITE(IOUT,34)
   34         FORMAT(' ERROR: When parameters are defined for the RCH',
     &      ' Package, at least one parameter',/,' must be specified',
     &      ' each stress period -- STOP EXECUTION (GWF2RCH8U1RPLL)')
              CALL USTOP(' ')
            END IF
            CALL UPARARRSUB2(TEMP,NCOL,NROW,0,INRECH,IN,IOUT,'RCH',
     1            ANAME(2),'RCH',IRCHPF)
          END IF
          N=0
          DO I=1,NROW
          DO J=1,NCOL
            N=N+1
            RECH(N)=TEMP(J,I)
          ENDDO
          ENDDO
        ELSE ! READ RECH FOR UNSTRUCTURED GRID
C3B-------INRECH=>0, SO READ RECHARGE RATE.
          IF(NPRCH.EQ.0) THEN
C
C3B1--------THERE ARE NO PARAMETERS, SO READ RECH USING U2DREL.
            CALL U2DREL(RECH,ANAME(2),1,NIRCH,0,IN,IOUT)
          ELSE
C
C3B2--------DEFINE RECH USING PARAMETERS.  INRECH IS THE NUMBER OF
C3B2--------PARAMETERS TO USE THIS STRESS PERIOD.
            CALL PRESET('RCH')
            WRITE(IOUT,33)
            IF(INRECH.EQ.0) THEN
              WRITE(IOUT,34)
              CALL USTOP(' ')
            END IF
            CALL UPARARRSUB2(RECH,NIRCH,1,0,INRECH,IN,IOUT,'RCH',
     1            ANAME(2),'RCH',IRCHPF)
          END IF
        ENDIF
      ENDIF
C
C5------IF NRCHOP=2 THEN A LAYER INDICATOR ARRAY IS NEEDED.  TEST INIRCH
C5------TO SEE HOW TO DEFINE IRCH.
        IF(NRCHOP.EQ.2) THEN
          IF(INIRCH.LT.0) THEN
C
C5A---------INIRCH<0, SO REUSE LAYER INDICATOR ARRAY FROM LAST STRESS PERIOD.
            WRITE(IOUT,2)
    2       FORMAT(1X,/1X,'REUSING IRCH FROM LAST STRESS PERIOD')
          ELSE
C
C5B---------INIRCH=>0, SO CALL U2DINT TO READ LAYER INDICATOR ARRAY(IRCH)
            IF(IUNSTR.EQ.0)THEN
              CALL U2DINT(ITEMP,ANAME(1),NROW,NCOL,0,IN,IOUT)
              N=0
              DO 57 IR=1,NROW
              DO 57 IC=1,NCOL
                N=N+1
                IF(ITEMP(IC,IR).LT.1 .OR. ITEMP(IC,IR).GT.NLAY) THEN
                  WRITE(IOUT,56) IC,IR,ITEMP(IC,IR)
   56             FORMAT(/1X,'INVALID LAYER NUMBER IN IRCH FOR COLUMN',
     1            I4,'  ROW',I4,'  :',I4)
                 CALL USTOP(' ')
                END IF
                IRCH(N) = (ITEMP(IC,IR)-1)*NROW*NCOL + (IR-1)*NCOL + IC
   57         CONTINUE
              NIRCH = NROW*NCOL
            ELSE
              CALL U2DINT(IRCH,ANAME(1),1,NIRCH,0,IN,IOUT)
C----------------------------------------------------
C ------------CHECK FOR IRCH BEING LARGER THAN NODES
              IFLAG = 0
              DO I=1,NIRCH
                IF(IRCH(I).GT.NODES)THEN
                  IFLAG = IRCH(I)
                  GO TO 112
                ENDIF
              ENDDO
112           CONTINUE
C ------------WRITE MESSAGE AND STOP IF IEVT IS LARGER THAN NODES
              IF(IFLAG.GT.0)THEN
                WRITE(IOUT,75)IFLAG,NODES
75              FORMAT('INDEX NODE NO.',I10,
     1          ', LARGER THAN TOTAL GWF NODES (',I10,'), STOPPING')
                STOP
              ENDIF
C----------------------------------------------------
            END IF
          END IF
        ELSE ! NRCHOP IS NOT 2 SO SET TOP LAYER OF NODES IN IRCH
          DO I=1,NIRCH
            IRCH(I) = I
          ENDDO
        END IF
C
C-------IF RECHARGE IS READ THEN MULTIPLY BY AREA TO GIVE FLUX
        IF(INRECH.GE.0) THEN
C
C4--------MULTIPLY RECHARGE RATE BY CELL AREA TO GET VOLUMETRIC RATE.
          DO 50 NN=1,NIRCH
            N = IRCH(NN)
            RECH(NN)=RECH(NN)*AREA(N)
   50     CONTINUE
        END IF
C----------------------------------------------------------------
C----------RECHARGE ZONES
      IF(IRTSOPT.EQ.0) GO TO 101
      IF(INiznrch.LE.0) THEN
C
C3A-----INiznrch=<0, SO REUSE iznrch ARRAY FROM LAST STRESS PERIOD.
        WRITE(IOUT,5)
    5   FORMAT(1X,/1X,'REUSING iznrch FROM LAST STRESS PERIOD')
      ELSEif(INiznrch.gt.0)then
C3B-----READ IZNRCH ARRAY AND FIRST TIME OF RTS FILE AT KPER=1
        mxznrch = iniznrch
        IF(IUNSTR.EQ.0)THEN
          CALL U2DINT(iznrch,ANAME(4),NROW,NCOL,0,IN,IOUT)
        ELSE
          CALL U2DINT(iznrch,ANAME(4),1,NIRCH,0,IN,IOUT)
        ENDIF
C3C-------READ FIRST LINE OF RTS FILE AT KPER=1
        IF(KPER.EQ.1)THEN
          inrts = IURTS
          allocate(tstartrch,tendrch,factrrch,rtsrch(mxznrch))
         read(inrts,*)tstartrch,tendrch,factrrch,(rtsrch(i),i=1,mxznrch)
         write(iout,7)tstartrch,tendrch,factrrch,(rtsrch(i),i=1,mxznrch)
7        format(2x,'*** RTS read - Tstart, Tend, Factor, Rts(mxznrch)'/
     1     5x,200g15.7)
C3D-------SET FLAGS FOR RTS AND ATS
          TIMRCH = TENDRCH
          IRTSRD = 0
        ENDIF
      ENDIF
C-----------------------------------------------------------------
C4--------APPLY RTS TO RECHARGE ARRAY IF RECHARGE OR ZONES CHANGE
        IF(INRECH.GE.0.OR.INIZNRCH.GT.0)THEN
c---------save original stress-period RECH in RECHSV array for later use
          IF(INRECH.GE.0)THEN
            DO NN=1,NIRCH
              RECHSV(NN) = RECH(NN)
            ENDDO
          ENDIF
c---------Add RTS recharge to RECH already on nodes
          DO 52 NN=1,NIRCH
          N = IRCH(NN)
          izr = iznrch(n)
          if(izr.ge.1.and.izr.le.mxznrch)
     *    RECH(NN)=RECHSV(NN) + rtsrch(izr)*AREA(N)*factrrch
   52     CONTINUE
          WRITE(IOUT,6)
6         FORMAT(2X,'*** RECH ARRAY UPDATED FROM RTS FILE ***')
        ENDIF
101   CONTINUE
C----------------------------------------------------------------
C----------UNCONFINED RECHARGE WITHOUT PONDING
      IF(IPONDOPT.EQ.0) GO TO 102
      IF(INSELEV.LE.0) THEN
C
C3A-----INSELEV<0, SO REUSE SELEV ARRAY FROM LAST STRESS PERIOD.
        WRITE(IOUT,4)
    4   FORMAT(1X,/1X,'REUSING SELEV FROM LAST STRESS PERIOD')
      ELSEif(INSELEV.gt.0)then
        IF(IUNSTR.EQ.0)THEN
          CALL U2DREL(SELEV,ANAME(3),NROW,NCOL,0,IN,IOUT)
        ELSE
          CALL U2DREL(SELEV,ANAME(3),1,NIRCH,0,IN,IOUT)
        ENDIF
      ENDIF
102   CONTINUE
C----------------------------------------------------------------
C----------CONCENTRATION OF RECHARGE FOR TRANSPORT
      IF(ICONCRCHOPT.EQ.0) GO TO 103
      IF(INCONC.LE.0) THEN
C
C3A-----INCONC<0, SO REUSE CONCENTRATION ARRAY FROM LAST STRESS PERIOD.
        WRITE(IOUT,8)
    8   FORMAT(1X,/1X,'REUSING CONCENTRATION FROM LAST STRESS PERIOD')
      ELSEif(INCONC.gt.0)then
        ICONCRCH = 0
        DO II=1,MCOMPT
!          WRITE(IOUT,*)(' READING FOR COMPONENT NUMBER',MCOMPT)
          WRITE(IOUT,*) ' READING FOR COMPONENT NUMBER',MCOMPT  !kkz - remove parentheses per JCH (alternative is to use a FORMAT)
          IF(IRCHCONC(II).NE.0)THEN
            ICONCRCH = ICONCRCH + 1
            IF(IUNSTR.EQ.0)THEN
             CALL U2DREL(RCHCONC(1,ICONCRCH),ANAME(5),NROW,NCOL,
     1             0,IN,IOUT)
            ELSE
             CALL U2DREL(RCHCONC(1,ICONCRCH),ANAME(5),1,NIRCH,0,IN,IOUT)
            ENDIF
          ENDIF
        ENDDO
      ENDIF
103   CONTINUE
C---------------------------------------------------------------
      DEALLOCATE(TEMP)
      DEALLOCATE(ITEMP)
C6------RETURN
      RETURN
      END
C----------------------------------------------
      subroutine FIRST_ACTIVE_BELOW(N)
C     ******************************************************************
C     FIND FIRST ACTIVE NODE BELOW NODE N
C     ******************************************************************
C
C        SPECIFICATIONS:
C     ------------------------------------------------------------------
      USE GLOBAL,      ONLY:IBOUND,IA,JA,JAS,NODLAY,IVC,IVSD,NODES
      INTEGER :: NNDLAY,JJ,N,II,IIS
C----------------------------------------------
      IF(IVSD.EQ.-1)THEN
C-------VERTICALLY ADJACENT NODE BELOW IS N + NNDLAY
        NNDLAY = NODLAY(1)
3       CONTINUE
        JJ = N + NNDLAY
        IF(JJ.GT.NODES) RETURN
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
            IF(JJ.GT.NODES) RETURN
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
      SUBROUTINE GWF2RCH8U1FM(KITER,KSTP,KPER)
C     ******************************************************************
C     GWF2RCH8U1FM - FORMULATE RECHARGE AND SMOOTH SEEPOUT
C
C     Recharge is smoothly reduced to zero as head rises above SELEV.
C     Groundwater discharge/seepout is smoothly activated above SELEV.
C
C     Both recharge and seepage are assembled with analytic derivatives
C     to improve nonlinear smoothness and reduce oscillation.
C     ******************************************************************
C
C        SPECIFICATIONS:
C     ------------------------------------------------------------------
      USE GLOBAL,      ONLY:IBOUND,RHS,IA,
     1  AMAT,HNEW,ISSFLG,BOT,TOP,AREA
      USE GWFRCHMODULE,ONLY:NRCHOP,RECH,IRCH,NIRCH,SELEV,ISELEV,GWDIS
      USE GSFGRAVHEAD, ONLY: SOIL_HEAD_DEPTH

      INTEGER, INTENT(IN) :: KPER
      INTEGER :: N,NN,ISS
      DOUBLE PRECISION RECHFLUX,pe,peseep,hd,rch,drchdh
      DOUBLE PRECISION celthick,fkseep,csepmx,surfdep,ponddep
      DOUBLE PRECISION qseep,dqseepdh
C     ------------------------------------------------------------------
C
      ISS=ISSFLG(KPER)

C     Initialize groundwater discharge returned to PRMS.
      GWDIS = 0.0

C     ponddep controls the rejected-recharge transition length.
C     surfdep controls the seepage/discharge transition length.
C     These should be large enough to avoid an abrupt on/off switch.
      ponddep = 1.0d-2
      surfdep = 1.0d-2

C3------FILL RECH ON ACTIVE NODE.
      DO 10 NN=1,NIRCH

        N = IRCH(NN)
        RECHFLUX = DBLE(RECH(NN))

C       Initialize diagnostic/local terms so debug write is safe.
        pe        = 0.0d0
        hd        = 0.0d0
        rch       = 0.0d0
        drchdh    = 0.0d0
        qseep     = 0.0d0
        dqseepdh  = 0.0d0
        csepmx    = 0.0d0

C---------------------------------------------------------
C-------FIND TOP-MOST ACTIVE NODE IF NOT N
C       Ensure NRCHOP=3 call is reachable before skipping inactive cells.
        IF(NRCHOP.EQ.3.AND.IBOUND(N).EQ.0)THEN
          CALL FIRST_ACTIVE_BELOW(N)
        ENDIF
C---------------------------------------------------------

C3A-----IF CELL IS VARIABLE HEAD, APPLY RECHARGE / SEEPAGE
        IF(IBOUND(N).GT.0) THEN

          GWDIS(NN) = 0.0

          IF(ISELEV.GT.0)THEN

            pe = DBLE(SELEV(NN))
            hd = HNEW(N)

C           Smooth recharge reduction and analytic derivative.
C           rch is positive recharge into groundwater, L3/T.
C           drchdh is d(rch)/d(head).
            CALL REALRECH_SMOOTH(pe,RECHFLUX,hd,ponddep,
     1                            rch,drchdh)

C           Assemble recharge:
C             RHS contribution is -rch(h)
C             rch(h) ~= rch0 + drchdh * (h - h0)
C             diag += drchdh
C             RHS  += -rch0 + drchdh*h0
            AMAT(IA(N)) = AMAT(IA(N)) + drchdh
            RHS(N)      = RHS(N) - rch + drchdh*HNEW(N)

C           Smooth seepage/discharge above seepage elevation.
C           qseep is positive outflow from groundwater, L3/T.
C           dqseepdh is d(qseep)/d(head).
            celthick = TOP(N) - BOT(N)
            IF(celthick.GT.0.0d0 .AND. AREA(N).GT.0.0d0)THEN

              fkseep = 1.0d0
              csepmx = fkseep * AREA(N) / (0.5d0 * celthick)
C             Soil-zone head is the seepage elevation plus the lagged
C             gravity-reservoir depth. Recharge rejection stays at SELEV.
              peseep = pe
              IF(ALLOCATED(SOIL_HEAD_DEPTH))THEN
                IF(N.GE.1.AND.N.LE.SIZE(SOIL_HEAD_DEPTH))THEN
                  IF(SOIL_HEAD_DEPTH(N).GT.0.0D0)
     1              peseep = pe + SOIL_HEAD_DEPTH(N)
                ENDIF
              ENDIF

              CALL SMOOTH_SEEP(peseep,HNEW(N),surfdep,csepmx,
     1                         qseep,dqseepdh)

C             Assemble seepage as a head-dependent outflow.
C
C             Equivalent source into groundwater:
C               qin(h) = -qseep(h)
C
C             Linearization:
C               qseep(h) ~= qseep0 + dqseepdh*(h - h0)
C               qin(h)   ~= -qseep0 - dqseepdh*(h - h0)
C
C             Matrix/RHS contribution:
C               diag -= dqseepdh
C               RHS  += qseep0 - dqseepdh*h0
C
C             For the purely linear case qseep = C*(h - pe),
C             this reduces to:
C               diag -= C
C               RHS  -= C*pe
              AMAT(IA(N)) = AMAT(IA(N)) - dqseepdh
              RHS(N)      = RHS(N) + qseep
     1                              - dqseepdh*HNEW(N)

            ENDIF

C           Groundwater discharge returned to PRMS. Rejected recharge
C           is kept out of this rate and is restored to gravity storage
C           after the iteration, as UZF does with finf_rej.
C           qseep is L3/T.
            IF(AREA(N).GT.0.0d0)THEN
              GWDIS(NN) = SNGL(qseep / AREA(N))
            ELSE
              GWDIS(NN) = 0.0
            ENDIF

          ELSE

C           Confined/simple recharge; no seepage elevation constraint.
            RHS(N)=RHS(N)-RECHFLUX

          ENDIF

        ENDIF

   10 CONTINUE

C
C6------RETURN
      RETURN
      END


      SUBROUTINE REALRECH_SMOOTH(pe,rechflux,hd,ponddep,
     1                           rch,drchdh)
C     ******************************************************************
C     REALRECH_SMOOTH
C
C     UZF saturation-excess rejection. Recharge is fully accepted when
C     the head is at least ponddep below the land surface, declines
C     linearly as the head rises, and is fully rejected at and above
C     the land surface.
C
C       rch = rechflux,                 drchdh = 0
C                                         for hd <= pe - ponddep
C       rch = rechflux * (pe - hd)/ponddep
C       drchdh = -rechflux / ponddep     inside the interval
C       rch = 0,                        drchdh = 0
C                                         for hd >= pe
C     ******************************************************************
      DOUBLE PRECISION pe,rechflux,hd,ponddep,rch,drchdh
      DOUBLE PRECISION depth

      rch = rechflux
      drchdh = 0.0d0

C     If recharge is zero or negative, do not apply ponding rejection.
C     This avoids creating artificial rejected recharge for non-positive
C     recharge periods.
      IF(rechflux.LE.0.0d0)THEN
        RETURN
      ENDIF

      depth = pe - hd

C     Protect against invalid smoothing length.
      IF(ponddep.LE.0.0d0)THEN
        IF(hd.GE.pe)THEN
          rch = 0.0d0
        ELSE
          rch = rechflux
        ENDIF
        drchdh = 0.0d0
        RETURN
      ENDIF

      IF(depth.GE.ponddep)THEN

        rch = rechflux
        drchdh = 0.0d0

      ELSEIF(depth.LE.0.0d0)THEN

        rch = 0.0d0
        drchdh = 0.0d0

      ELSE

        rch = rechflux * depth / ponddep
        drchdh = -rechflux / ponddep

      ENDIF

      RETURN
      END


      SUBROUTINE SMOOTH_SEEP(pe,hd,surfdep,csepmx,
     1                       qseep,dqseepdh)
C     ******************************************************************
C     SMOOTH_SEEP
C
C     Smoothly activates groundwater discharge above seepage elevation.
C
C     qseep is positive outflow from groundwater.
C
C     For hd <= pe:
C       qseep = 0
C       dqseepdh = 0
C
C     For pe < hd < pe + surfdep:
C       qseep = csepmx * surfdep * f(t)
C       f(t)  = 2 t**2 - t**3
C
C     For hd >= pe + surfdep:
C       qseep = csepmx * (hd - pe)
C       dqseepdh = csepmx
C
C     This is C1 continuous at both hd = pe and hd = pe + surfdep.
C     ******************************************************************
      DOUBLE PRECISION pe,hd,surfdep,csepmx,qseep,dqseepdh
      DOUBLE PRECISION depth,t,f,dfdt

      depth = hd - pe
      qseep = 0.0d0
      dqseepdh = 0.0d0

      IF(csepmx.LE.0.0d0)THEN
        RETURN
      ENDIF

      IF(depth.LE.0.0d0)THEN

        qseep = 0.0d0
        dqseepdh = 0.0d0

      ELSEIF(surfdep.LE.0.0d0)THEN

C       Degenerate case: immediate linear discharge.
        qseep = csepmx * depth
        dqseepdh = csepmx

      ELSEIF(depth.LT.surfdep)THEN

        t = depth / surfdep

C       f(0)=0, f'(0)=0, f(1)=1, f'(1)=1.
        f = 2.0d0*t*t - t*t*t
        dfdt = 4.0d0*t - 3.0d0*t*t

        qseep = csepmx * surfdep * f
        dqseepdh = csepmx * dfdt

      ELSE

        qseep = csepmx * depth
        dqseepdh = csepmx

      ENDIF

      RETURN
      END


      SUBROUTINE REALRECH(pe,rechflux,hd,rch)
C     ******************************************************************
C     REALRECH
C
C     Compatibility wrapper for any existing calls that still expect the
C     original REALRECH interface.
C
C     Uses the same smooth recharge function with ponddep = 0.01.
C     ******************************************************************
      DOUBLE PRECISION pe,rechflux,hd,rch
      DOUBLE PRECISION ponddep,drchdh

      ponddep = 1.0d-2
      CALL REALRECH_SMOOTH(pe,rechflux,hd,ponddep,rch,drchdh)

      RETURN
      END
c----------------------------------------------
      SUBROUTINE GWF2RCH8U1BD(KSTP,KPER,INBCT)
C     ******************************************************************
C     CALCULATE VOLUMETRIC BUDGET FOR RECHARGE
C     GWF2RCH8U1BD - BUDGET FOR RECHARGE AND GW DISCHARGE (SEEPOUT)
C     ******************************************************************
C
C        SPECIFICATIONS:
C     ------------------------------------------------------------------
      USE GLOBAL,  ONLY:IOUT,NCOL,NROW,NLAY,IBOUND,BUFF,NODES,
     1             IUNSTR,hnew,FMBE,AREA,TOP,BOT
      USE GWFBASMODULE,ONLY:MSUM,VBVL,VBNM,ICBCFL,DELT,PERTIM,TOTIM
      USE GWFRCHMODULE,ONLY:NRCHOP,IRCHCB,RECH,IRCH,NIRCH,
     1                      SELEV,ISELEV,RCHF,GWDIS
      USE GSFGRAVHEAD, ONLY: SOIL_HEAD_DEPTH
C
      DOUBLE PRECISION RATIN,RATOUT,QQ
      DOUBLE PRECISION RECHFLUX,pe,hd,rch
      CHARACTER*16 TEXT
      INTEGER,ALLOCATABLE,DIMENSION(:,:) :: ITEMP
      INTEGER,ALLOCATABLE,DIMENSION(:) :: IBUFF
      DATA TEXT /'        RECHARGE'/
      INTEGER, INTENT(IN) :: KSTP,KPER,INBCT
      INTEGER :: IBD, N, NN, I, J
      DOUBLE PRECISION :: RATOUT_GW, h, QQ_gw
      DOUBLE PRECISION :: celthick, fkseep, csepmx, csep
      DOUBLE PRECISION :: surfdep,ZERO,peseep
      REAL :: Q
      CHARACTER*16 TEXT2
      DATA TEXT2 /'    GW-DISCHARGE'/
C     ------------------------------------------------------------------
C
C2------CLEAR THE RATE ACCUMULATORS.
      ZERO=0.0D0
      RATIN=ZERO
      RATOUT=ZERO
      RATOUT_GW  = ZERO
      GWDIS      = 0.0
      surfdep    = 1.0d-2
C
C3------CLEAR THE BUFFER & SET FLAG FOR SAVING CELL-BY-CELL FLOW TERMS.
      BUFF=0.0
      IF(INBCT.GT.0)THEN
          RCHF = 0.0
      ENDIF
      IBD=0
      IF(IRCHCB.GT.0) IBD=ICBCFL
      ALLOCATE(IBUFF(NIRCH))
      IBUFF = 0
C
C5------PROCESS EACH RECHARGE CELL LOCATION.
        DO 10 NN=1,NIRCH
        N = IRCH(NN)
        RECHFLUX = RECH(NN)
C       Keep NRCHOP==3 behavior consistent with FM (try first active below if needed)
C---------------------------------------------------------
C-------FIND TOP-MOST ACTIVE NODE IF NOT N
        IF(NRCHOP.EQ.3.AND.IBOUND(N).EQ.0)THEN
          CALL FIRST_ACTIVE_BELOW(N)
        ENDIF
        IBUFF(NN) = N
C---------------------------------------------------------
C5A-----IF CELL IS VARIABLE HEAD, THEN DO BUDGET FOR IT.
        IF(IBOUND(N).GT.0) THEN
C       Recharge contribution (sign handled per REALRECH definition)
          IF(ISELEV.GT.0)THEN
            pe = dble( SELEV(nn) )
            hd = hnew(n)
            call realrech(pe,rechflux,hd,rch)
            QQ=rch
          ELSE
            QQ = RECHFLUX
          ENDIF
          Q=sngl( QQ )
C
C5B-----ADD RECH TO BUFF.
          BUFF(N)=Q
          IF(INBCT.GT.0) RCHF(NN) = Q
          FMBE(N) = FMBE(N) + QQ
C
C5C-----IF RECH POSITIVE ADD IT TO RATIN, ELSE ADD IT TO RATOUT.
          IF(QQ.GE.ZERO) THEN
            RATIN=RATIN+QQ
          ELSE
            RATOUT=RATOUT-QQ
          END IF
        END IF
C       Groundwater discharge (seepout) reported as OUT using same smoothing/clipping
        IF(ISELEV.GT.0) THEN
          h = HNEW(N)
          pe = DBLE(SELEV(NN))
          peseep = pe
          IF(ALLOCATED(SOIL_HEAD_DEPTH))THEN
            IF(N.GE.1.AND.N.LE.SIZE(SOIL_HEAD_DEPTH))THEN
              IF(SOIL_HEAD_DEPTH(N).GT.0.0D0)
     1          peseep = pe + SOIL_HEAD_DEPTH(N)
            ENDIF
          ENDIF
          celthick = TOP(N) - BOT(N)
          IF(celthick.GT.0.0D0 .AND. AREA(N).GT.0.0D0)THEN
            fkseep = 1.0d0
            csepmx = fkseep * AREA(N) / (0.5D0 * celthick)
            CALL SMOOTH_SEEP(peseep,h,surfdep,csepmx,QQ_gw,csep)
            RATOUT_GW = RATOUT_GW + QQ_gw
            GWDIS(NN) = SNGL(QQ_gw / AREA(N))
          ENDIF
        END IF
   10   CONTINUE
C
C8------IF CELL-BY-CELL FLOW TERMS SHOULD BE SAVED, CALL APPROPRIATE
C8------UTILITY MODULE TO WRITE THEM.
      IF(IUNSTR.EQ.0)THEN
        IF(IBD.EQ.1) CALL UBUDSV(KSTP,KPER,TEXT,IRCHCB,BUFF,NCOL,NROW,
     1                          NLAY,IOUT)
        IF(IBD.EQ.2) THEN
          ALLOCATE(ITEMP(NCOL,NROW))
          N=0
          DO I=1,NROW
            DO J=1,NCOL
              N=N+1
              ITEMP(J,I)= (IBUFF(N)-1) / (NCOL*NROW) + 1
            ENDDO
          ENDDO
          CALL UBDSV3(KSTP,KPER,TEXT,IRCHCB,BUFF,ITEMP,NRCHOP,
     1                NCOL,NROW,NLAY,IOUT,DELT,PERTIM,TOTIM,IBOUND)
          DEALLOCATE(ITEMP)
        ENDIF
      ELSE
        IF(IBD.EQ.1) CALL UBUDSVU(KSTP,KPER,TEXT,IRCHCB,BUFF,NODES,
     1                          IOUT,PERTIM,TOTIM)
        IF(IBD.EQ.2) CALL UBDSV3U(KSTP,KPER,TEXT,IRCHCB,BUFF,IBUFF,
     1           NIRCH,NRCHOP,NODES,IOUT,DELT,PERTIM,TOTIM,IBOUND)
      ENDIF
C
C9------MOVE TOTAL RECHARGE RATE INTO VBVL FOR PRINTING BY BAS1OT.
C     Report RECHARGE budget line
      VBVL(4,MSUM)=RATOUT
      VBVL(3,MSUM)=RATIN
C
C10-----ADD RECHARGE FOR TIME STEP TO RECHARGE ACCUMULATOR IN VBVL.
      VBVL(2,MSUM)=VBVL(2,MSUM)+RATOUT*DELT
      VBVL(1,MSUM)=VBVL(1,MSUM)+RATIN*DELT
C
C11-----MOVE BUDGET TERM LABELS TO VBNM FOR PRINT BY MODULE BAS_OT.
      VBNM(MSUM)=TEXT
C
C12-----INCREMENT BUDGET TERM COUNTER.
      MSUM=MSUM+1

C     Report GW-DISCHARGE (seepout) budget line
      VBVL(3,MSUM) = ZERO
      VBVL(4,MSUM) = RATOUT_GW
      VBVL(2,MSUM) = VBVL(2,MSUM)+RATOUT_GW*DELT
      VBNM(MSUM)   = TEXT2
      MSUM         = MSUM + 1

C     Optional CBC output of GW discharge (negative out of cell)
      IF(IRCHCB.GT.0 .AND. IBD.GE.1) THEN
        BUFF = 0.0
        DO NN=1, NIRCH
          BUFF(IRCH(NN)) = -GWDIS(NN)
        END DO
        IF(IUNSTR.EQ.0) THEN
          CALL UBUDSV(KSTP,KPER,TEXT2,IRCHCB,BUFF,1,1,1,IOUT)
        ELSE
          CALL UBUDSVU(KSTP,KPER,TEXT2,IRCHCB,BUFF,NODES,IOUT,PERTIM,
     +                 TOTIM)
        END IF
      END IF
c
      DEALLOCATE(IBUFF)
C
C13-----RETURN
      RETURN
      END
C     ******************************************************************
C     GWF2RCH8U1DA - DEALLOCATE DATA
C     ******************************************************************
C----------------------------------------------------------------
      SUBROUTINE GWF2RCH8U1DA(INBCT)
C  Deallocate RCH DATA
      USE GWFRCHMODULE
      INTEGER ALLOC_ERR, INBCT
C
        DEALLOCATE(NRCHOP,IRCHCB,MXNDRCH, STAT = ALLOC_ERR)
        DEALLOCATE(NPRCH,IRCHPF,INIRCH,NIRCH, STAT = ALLOC_ERR)
        DEALLOCATE(INRTS,TIMRCH,IRTSRD, STAT = ALLOC_ERR)
        DEALLOCATE(IPONDOPT,ICONCRCHOPT, STAT = ALLOC_ERR)
        DEALLOCATE(RECH, STAT = ALLOC_ERR)
        DEALLOCATE(IRCH, STAT = ALLOC_ERR)
        DEALLOCATE(iznrch, STAT = ALLOC_ERR)
        DEALLOCATE(ISELEV,SELEV,RECHSV,GWDIS, STAT = ALLOC_ERR)
        DEALLOCATE(IRCHCONC, STAT = ALLOC_ERR)
        DEALLOCATE(RCHCONC, STAT = ALLOC_ERR)
C-------RTS-related allocations
        IF(IRTSOPT.EQ.1)THEN
          DEALLOCATE(MXZNRCH, STAT = ALLOC_ERR)
          DEALLOCATE(TSTARTRCH,TENDRCH, STAT = ALLOC_ERR)
          DEALLOCATE(FACTRRCH,RTSRCH, STAT = ALLOC_ERR)
        ENDIF
        DEALLOCATE(IRTSOPT)
C-------Transport-related allocations
        IF(INBCT.GT.0)THEN
          DEALLOCATE(RCHF, STAT = ALLOC_ERR)
        ENDIF
C
      RETURN
      END
