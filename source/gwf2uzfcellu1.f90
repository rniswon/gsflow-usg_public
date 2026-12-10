subroutine GWF2UZF1AR(IN)
! Allocate the cell-based UZF package and read static 3-D arrays.
! Item 1: IUZFCB IETFLG ISEEPFLG IGWETFLG NTRAIL NWAVESETS
!   optional keywords on that line:
!     WCSAVE unit   write cell-average water content when OC saves heads
!     WCREAD unit   read a saved cell-average file as the initial water content
! Then, for each layer on a structured grid (or once over NODES when
! unstructured): IUZFBND, VKS, THTR, THTS, THTI, EPS, SURFDEP.
! Land-surface flags and vertical links are built from the grid.
  use GLOBAL
  use GWFUZFMODULE
  implicit none
  integer, intent(in) :: IN
  character(len=400) :: LINE
  integer :: I, N, LLOC, ISTART, ISTOP, NLAND, IDUM
  double precision :: R
  double precision :: SD, VK, TR, TS, TI, EP, AREAC
  integer :: LF, IV
  integer, allocatable :: IBIN(:)
  double precision, allocatable :: VFULL(:), TRFULL(:), TSFULL(:)
  double precision, allocatable :: TIFULL(:), EPFULL(:), SDFULL(:)

  write(IOUT, *)
  write(IOUT, '(1X,A)') 'UZF -- CELL-BASED UNSATURATED ZONE PACKAGE'
  write(IOUT, '(1X,A,I5)') 'INPUT READ FROM UNIT ', IN

  call URDCOM(IN, IOUT, LINE)
  LLOC = 1
  call URWORD(LINE, LLOC, ISTART, ISTOP, 2, IUZFCB, R, IOUT, IN)
  call URWORD(LINE, LLOC, ISTART, ISTOP, 2, IETFLG, R, IOUT, IN)
  call URWORD(LINE, LLOC, ISTART, ISTOP, 2, ISEEPFLG, R, IOUT, IN)
  call URWORD(LINE, LLOC, ISTART, ISTOP, 2, IGWETFLG, R, IOUT, IN)
  call URWORD(LINE, LLOC, ISTART, ISTOP, 2, NTRAILWAV, R, IOUT, IN)
  call URWORD(LINE, LLOC, ISTART, ISTOP, 2, NWAVESETS, R, IOUT, IN)
  IWCUN = 0
  IWCRD = 0
  do
    call URWORD(LINE, LLOC, ISTART, ISTOP, 1, IDUM, R, IOUT, IN)
    if (LINE(ISTART:ISTOP) == ' ') exit
    if (LINE(ISTART:ISTOP) == 'WCSAVE') then
      call URWORD(LINE, LLOC, ISTART, ISTOP, 2, IWCUN, R, IOUT, IN)
    else if (LINE(ISTART:ISTOP) == 'WCREAD') then
      call URWORD(LINE, LLOC, ISTART, ISTOP, 2, IWCRD, R, IOUT, IN)
    else
      write(IOUT, '(1X,A,A)') 'UZF unrecognized option: ', LINE(ISTART:ISTOP)
      call USTOP('UZF unrecognized option')
    end if
  end do
  if (IWCUN > 0 .and. IWCUN == IWCRD) &
    call USTOP('UZF WCSAVE and WCREAD must use different units')
  if (NTRAILWAV < 1) call USTOP('UZF NTRAIL must be at least 1')
  if (NWAVESETS < 2) call USTOP('UZF NWAVESETS must be at least 2')
  if (IETFLG < 0 .or. IETFLG > 2) call USTOP('UZF IETFLG must be 0, 1, or 2')
  write(IOUT, '(1X,A,I5)') 'UZF CBC UNIT (0 = NONE) = ', IUZFCB
  write(IOUT, '(1X,A,I5)') 'IETFLG = ', IETFLG
  write(IOUT, '(1X,A,I5)') 'ISEEPFLG = ', ISEEPFLG
  write(IOUT, '(1X,A,I5)') 'IGWETFLG = ', IGWETFLG
  write(IOUT, '(1X,A,I5)') 'NTRAIL = ', NTRAILWAV
  write(IOUT, '(1X,A,I5)') 'NWAVESETS = ', NWAVESETS
  if (IWCUN > 0) write(IOUT, '(1X,A,I5)') &
    'CELL-AVERAGE WATER CONTENT WILL BE SAVED ON UNIT ', IWCUN
  if (IWCRD > 0) write(IOUT, '(1X,A,I5)') &
    'CELL-AVERAGE WATER CONTENT WILL BE READ FROM UNIT ', IWCRD

  allocate(IBIN(NODES), VFULL(NODES), TRFULL(NODES), TSFULL(NODES))
  allocate(TIFULL(NODES), EPFULL(NODES), SDFULL(NODES))
  allocate(IUZFBND(NODES))
  call UZF_READ_INT('UZF BOUNDARY (0/1)', IN, IBIN)
  call UZF_READ_REAL('UZF VERTICAL K', IN, VFULL)
  call UZF_READ_REAL('UZF RESIDUAL WC', IN, TRFULL)
  call UZF_READ_REAL('UZF SATURATED WC', IN, TSFULL)
  call UZF_READ_REAL('UZF INITIAL WC', IN, TIFULL)
  call UZF_READ_REAL('UZF BROOKS-COREY EPS', IN, EPFULL)
  call UZF_READ_REAL('UZF SURFACE DEPTH', IN, SDFULL)
  IUZFBND = IBIN

  NUZF = 0
  do N = 1, NODES
    if (IBIN(N) > 0 .and. IBOUND(N) /= 0) NUZF = NUZF + 1
  end do
  if (NUZF < 1) call USTOP('UZF has no active cells')
  allocate(NODENUM(NUZF), UZIDX(NODES))
  UZIDX = 0
  I = 0
  do N = 1, NODES
    if (IBIN(N) > 0 .and. IBOUND(N) /= 0) then
      I = I + 1
      NODENUM(I) = N
      UZIDX(N) = I
    end if
  end do

  allocate(thtr(NUZF), thts(NUZF), thti(NUZF), eps(NUZF))
  allocate(extwc(NUZF), ha(NUZF), hroot(NUZF), rootact(NUZF))
  allocate(etact(NUZF))
  allocate(uzspst(NWAVESETS, NUZF), uzthst(NWAVESETS, NUZF))
  allocate(uzflst(NWAVESETS, NUZF), uzdpst(NWAVESETS, NUZF))
  allocate(nwavst(NUZF), nwav(NUZF), ntrail(NUZF))
  allocate(totflux(NUZF), sinf(NUZF), finf(NUZF))
  allocate(pet(NUZF), petmax(NUZF), extdp(NUZF), extdpuz(NUZF))
  allocate(finf_rej(NUZF), gwet(NUZF))
  allocate(uzfarea(NUZF), cellarea(NUZF))
  allocate(celtop(NUZF), celbot(NUZF), landtop(NUZF))
  allocate(watab(NUZF), watabold(NUZF))
  allocate(vks(NUZF), surfdep(NUZF))
  allocate(surflux(NUZF), surfluxbelow(NUZF), surfseep(NUZF))
  allocate(gwpet(NUZF), landflag(NUZF), ivertcon(NUZF), wtbelow(NUZF))
  allocate(pet_spec(NUZF), extdp_spec(NUZF), extwc_spec(NUZF))
  allocate(ha_spec(NUZF), hroot_spec(NUZF), rootact_spec(NUZF))
  allocate(wcnew(NUZF), wcold(NUZF))
  allocate(rchrate(NUZF), gwdrate(NUZF), rejrate(NUZF))
  allocate(uzetrate(NUZF), qstorate(NUZF))
  allocate(uzth_iter(NWAVESETS), uzdp_iter(NWAVESETS))
  allocate(uzfl_iter(NWAVESETS), uzsp_iter(NWAVESETS))
  allocate(uzth_et(NWAVESETS), uzdp_et(NWAVESETS))
  allocate(uzfl_et(NWAVESETS), uzsp_et(NWAVESETS))

  thtr = 0.0d0
  thts = 0.0d0
  thti = 0.0d0
  eps = 0.0d0
  extwc = 0.0d0
  ha = 0.0d0
  hroot = 0.0d0
  rootact = 0.0d0
  etact = 0.0d0
  uzspst = 0.0d0
  uzthst = 0.0d0
  uzflst = 0.0d0
  uzdpst = 0.0d0
  nwavst = 1
  nwav = NWAVESETS
  ntrail = 0
  totflux = 0.0d0
  sinf = 0.0d0
  finf = 0.0d0
  pet = 0.0d0
  petmax = 0.0d0
  extdp = 0.0d0
  extdpuz = 0.0d0
  finf_rej = 0.0d0
  gwet = 0.0d0
  uzfarea = 0.0d0
  cellarea = 0.0d0
  celtop = 0.0d0
  celbot = 0.0d0
  landtop = 0.0d0
  watab = 0.0d0
  watabold = 0.0d0
  vks = 0.0d0
  surfdep = 0.0d0
  surflux = 0.0d0
  surfluxbelow = 0.0d0
  surfseep = 0.0d0
  gwpet = 0.0d0
  landflag = 0
  ivertcon = 0
  wtbelow = 1
  pet_spec = 0.0d0
  extdp_spec = 0.0d0
  extwc_spec = 0.0d0
  ha_spec = 0.0d0
  hroot_spec = 0.0d0
  rootact_spec = 0.0d0
  wcnew = 0.0d0
  wcold = 0.0d0
  rchrate = 0.0d0
  gwdrate = 0.0d0
  rejrate = 0.0d0
  uzetrate = 0.0d0
  qstorate = 0.0d0
  UZBVL = 0.0d0
  uzth_iter = 0.0d0
  uzdp_iter = 0.0d0
  uzfl_iter = 0.0d0
  uzsp_iter = 0.0d0
  uzth_et = 0.0d0
  uzdp_et = 0.0d0
  uzfl_et = 0.0d0
  uzsp_et = 0.0d0
  nwav_iter = 0
  nwav_et = 0
  ISSFLAGOLD = 0

  call UZF_BUILD_LINKS()
  if (IWCRD > 0) call UZF_READ_WCAVG(TIFULL, TRFULL, TSFULL)
  NLAND = 0
  do I = 1, NUZF
    N = NODENUM(I)
    AREAC = AREA(N)
    if (AREAC <= 0.0d0) then
      write(IOUT, '(1X,A,I8)') 'UZF cell area is not positive at node ', N
      call USTOP('UZF cell area is not positive')
    end if
    SD = SDFULL(N)
    VK = VFULL(N)
    TR = TRFULL(N)
    TS = TSFULL(N)
    TI = TIFULL(N)
    EP = EPFULL(N)
    LF = landflag(I)
    IV = ivertcon(I)
    if (VK <= 0.0d0) call USTOP('UZF VKS must be greater than 0')
    if (TR <= 0.0d0) call USTOP('UZF THTR must be greater than 0')
    if (TS <= TR) call USTOP('UZF THTS must be greater than THTR')
    if (TI < TR .or. TI > TS) call USTOP('UZF THTI must lie between THTR and THTS')
    if (EP < 3.5d0 .or. EP > 14.0d0) call USTOP('UZF EPS must be between 3.5 and 14')
    if (LF == 1) then
      if (SD <= 0.0d0) call USTOP('UZF SURFDEP must be greater than 0 on land cells')
      if (SD >= (TOP(N) - BOT(N))) call USTOP('UZF SURFDEP exceeds cell thickness')
      NLAND = NLAND + 1
    end if
    call setdata(I, AREAC, TOP(N), BOT(N), SD, VK, TR, TS, TI, EP, NTRAILWAV, LF, IV)
    nwav(I) = NWAVESETS
    call sethead(I, HNEW(N))
  end do
  call UZF_BUILD_ORDER()
  call UZF_MAKE_BINS()
  write(IOUT, '(1X,A,I8)') 'NUMBER OF UZF CELLS = ', NUZF
  write(IOUT, '(1X,A,I8)') 'NUMBER OF UZF LAND-SURFACE CELLS = ', NLAND
end subroutine GWF2UZF1AR

subroutine UZF_MAKE_BINS()
! Build 51 log-spaced infiltration rates from 1e-4 to 86400 L/day,
! converted into the model time and length units.
  use GLOBAL
  use GWFUZFMODULE, only: fbins
  implicit none
  integer :: ivol
  double precision :: fkmax, fkmin, range, finc
  if (ITMUNI == 0 .or. LENUNI == 0) then
    write(IOUT, '(1X,A)') &
      'UZF: time or length units are undefined. Infiltration bins assume days and meters.'
  end if
  fkmax = 86400.0d0
  fkmin = 1.0d-4
  if (ITMUNI == 1) then
    fkmax = fkmax / 86400.0d0
    fkmin = fkmin / 86400.0d0
  else if (ITMUNI == 2) then
    fkmax = fkmax / 1440.0d0
    fkmin = fkmin / 1440.0d0
  else if (ITMUNI == 3) then
    fkmax = fkmax / 24.0d0
    fkmin = fkmin / 24.0d0
  else if (ITMUNI == 5) then
    fkmax = fkmax * 365.0d0
    fkmin = fkmin * 365.0d0
  end if
  if (LENUNI == 1) then
    fkmax = fkmax / 0.3048d0
    fkmin = fkmin / 0.3048d0
  else if (LENUNI == 3) then
    fkmax = fkmax * 100.0d0
    fkmin = fkmin * 100.0d0
  end if
  range = LOG(fkmax) - LOG(fkmin)
  finc = range / 50.0d0
  fbins(1) = LOG(fkmin)
  do ivol = 2, 51
    fbins(ivol) = fbins(ivol - 1) + finc
    fbins(ivol - 1) = EXP(fbins(ivol - 1))
  end do
  fbins(51) = EXP(fbins(51))
  write(IOUT, '(1X,A,1PE12.4,A,1PE12.4)') &
    'UZF INFILTRATION BINS FROM ', fbins(1), ' TO ', fbins(51)
end subroutine UZF_MAKE_BINS

subroutine GWF2UZF1RP(IN, KPER)
! Read stress-period arrays.
! INFINF INPET INEXTDP INEXTWC INHA
! A positive flag reads that 3-D array. Zero reuses the previous array.
  use GLOBAL
  use GWFUZFMODULE
  implicit none
  integer, intent(in) :: IN, KPER
  character(len=400) :: LINE
  integer :: INFINF, INPET, INEXTDP, INEXTWC, INHA
  integer :: LLOC, ISTART, ISTOP, I, ISS
  double precision :: R
  double precision, allocatable :: FULL(:)

  write(IOUT, '(1X,/,1X,A,I5)') 'UZF STRESS PERIOD ', KPER
  call URDCOM(IN, IOUT, LINE)
  LLOC = 1
  INFINF = 0
  INPET = 0
  INEXTDP = 0
  INEXTWC = 0
  INHA = 0
  call URWORD(LINE, LLOC, ISTART, ISTOP, 2, INFINF, R, IOUT, IN)
  call URWORD(LINE, LLOC, ISTART, ISTOP, 2, INPET, R, IOUT, IN)
  call URWORD(LINE, LLOC, ISTART, ISTOP, 2, INEXTDP, R, IOUT, IN)
  call URWORD(LINE, LLOC, ISTART, ISTOP, 2, INEXTWC, R, IOUT, IN)
  call URWORD(LINE, LLOC, ISTART, ISTOP, 2, INHA, R, IOUT, IN)
  if (KPER == 1 .and. INFINF <= 0) &
    call USTOP('UZF first stress period must supply infiltration')

  allocate(FULL(NODES))
  if (INFINF > 0) then
    call UZF_READ_REAL('UZF INFILTRATION', IN, FULL)
    do I = 1, NUZF
      sinf(I) = FULL(NODENUM(I))
    end do
  end if
  if (INPET > 0) then
    call UZF_READ_REAL('UZF PET', IN, FULL)
    do I = 1, NUZF
      pet_spec(I) = FULL(NODENUM(I))
    end do
  end if
  if (INEXTDP > 0) then
    call UZF_READ_REAL('UZF EXTINCTION DEPTH', IN, FULL)
    do I = 1, NUZF
      extdp_spec(I) = FULL(NODENUM(I))
    end do
  end if
  if (INEXTWC > 0) then
    call UZF_READ_REAL('UZF EXTINCTION WC', IN, FULL)
    do I = 1, NUZF
      extwc_spec(I) = FULL(NODENUM(I))
    end do
  end if
  if (INHA > 0) then
    call UZF_READ_REAL('UZF HA', IN, FULL)
    do I = 1, NUZF
      ha_spec(I) = FULL(NODENUM(I))
    end do
    call UZF_READ_REAL('UZF HROOT', IN, FULL)
    do I = 1, NUZF
      hroot_spec(I) = FULL(NODENUM(I))
    end do
    call UZF_READ_REAL('UZF ROOT ACTIVITY', IN, FULL)
    do I = 1, NUZF
      rootact_spec(I) = FULL(NODENUM(I))
    end do
  end if

  ISS = 0
  if (ISSFLG(KPER) /= 0) ISS = 1
  if ((ISS == 0 .and. KPER == 1) .or. &
      (KPER == 2 .and. ISSFLAGOLD == 1)) then
    do I = 1, NUZF
      call setwaves(I)
      wcnew(I) = get_wcnew(I)
      wcold(I) = wcnew(I)
    end do
  end if
  ISSFLAGOLD = ISS
end subroutine GWF2UZF1RP

subroutine GWF2UZF1AD(KPER, KSTP)
! Copy the previous water content forward and refresh boundary values.
! Freeze the water-table cell from the heads at the start of the step.
  use GLOBAL, only: HNEW, IBOUND
  use GWFUZFMODULE
  implicit none
  integer, intent(in) :: KPER, KSTP
  integer :: II, I, N
  if (NUZF < 1) return
  do II = 1, NUZF
    I = ISOLVE(II)
    N = NODENUM(I)
    wtbelow(I) = 1
    if (IBOUND(N) > 0) then
      if (HNEW(N) > celbot(I)) wtbelow(I) = 0
    end if
    wcold(I) = wcnew(I)
    call advance(I)
    call setdatafinf(I, sinf(I))
    call setdataet(I, ivertcon(I), pet_spec(I), extdp_spec(I))
    call setdataetwc(I, ivertcon(I), extwc_spec(I))
    call setdataetha(I, ivertcon(I), ha_spec(I), hroot_spec(I), rootact_spec(I))
  end do
end subroutine GWF2UZF1AD

subroutine GWF2UZF1FM(KPER, KSTP, KITER)
! Add UZF terms to the groundwater equations. Waves are restored after
! each iteration and are committed later in the budget routine.
  use GWFUZFMODULE
  implicit none
  integer, intent(in) :: KPER, KSTP, KITER
  UZF_KPER = KPER
  call UZF_CELL_LOOP(.true.)
end subroutine GWF2UZF1FM

subroutine GWF2UZF1BD(KSTP, KPER)
! Commit waves for a successful time step and add UZF to the volumetric budget.
  use GLOBAL, only: IOUT, NODES, NCOL, NROW, NLAY, IUNSTR, IBOUND, BUFF
  use GWFBASMODULE, only: MSUM, VBVL, VBNM, DELT, ICBCFL, IBUDFL, &
                          PERTIM, TOTIM
  use GWFUZFMODULE
  implicit none
  integer, intent(in) :: KSTP, KPER
  integer :: I
  double precision :: RIN, ROUT
  character(len=16) :: TEXT
  UZF_KPER = KPER
  call UZF_CELL_LOOP(.false.)

  RIN = 0.0d0
  ROUT = 0.0d0
  do I = 1, NUZF
    if (rchrate(I) >= 0.0d0) then
      RIN = RIN + rchrate(I)
    else
      ROUT = ROUT - rchrate(I)
    end if
  end do
  call UZF_ADD_BUDGET(RIN, ROUT, 'UZF RECHARGE')
  if (IUZFCB > 0 .and. ICBCFL /= 0) then
    BUFF = 0.0
    do I = 1, NUZF
      BUFF(NODENUM(I)) = real(rchrate(I))
    end do
    TEXT = 'UZF RECHARGE'
    if (IUNSTR == 0) then
      call UBUDSV(KSTP, KPER, TEXT, IUZFCB, BUFF, NCOL, NROW, NLAY, IOUT)
    else
      call UBUDSVU(KSTP, KPER, TEXT, IUZFCB, BUFF, NODES, IOUT, PERTIM, TOTIM)
    end if
  end if

  if (ISEEPFLG > 0) then
    RIN = 0.0d0
    ROUT = 0.0d0
    do I = 1, NUZF
      if (gwdrate(I) >= 0.0d0) then
        ROUT = ROUT + gwdrate(I)
      else
        RIN = RIN - gwdrate(I)
      end if
    end do
    call UZF_ADD_BUDGET(RIN, ROUT, 'UZF DISCHARGE')
  end if

  if (IGWETFLG > 0) then
    RIN = 0.0d0
    ROUT = 0.0d0
    do I = 1, NUZF
      if (gwet(I) >= 0.0d0) then
        ROUT = ROUT + gwet(I)
      else
        RIN = RIN - gwet(I)
      end if
    end do
    call UZF_ADD_BUDGET(RIN, ROUT, 'UZF GW ET')
  end if

  call UZF_ACCUM_BUDGET()
  if (IBUDFL /= 0) call UZF_WRITE_BUDGET(KSTP, KPER)
  call UZF_SAVE_WCAVG(KSTP, KPER)
end subroutine GWF2UZF1BD

subroutine UZF_ACCUM_BUDGET()
! Sum this time step into the UZF volumetric budget.
  use GWFBASMODULE, only: DELT
  use GWFUZFMODULE
  implicit none
  integer :: I
  double precision :: RIN(7), ROUT(7)
  RIN = 0.0d0
  ROUT = 0.0d0
  do I = 1, NUZF
    if (landflag(I) == 1) RIN(1) = RIN(1) + surflux(I) * uzfarea(I)
    if (rejrate(I) >= 0.0d0) then
      RIN(1) = RIN(1) + rejrate(I)
      ROUT(4) = ROUT(4) + rejrate(I)
    else
      ROUT(1) = ROUT(1) - rejrate(I)
      RIN(4) = RIN(4) - rejrate(I)
    end if
    call UZF_SPLIT(-qstorate(I), RIN(2), ROUT(2))
    call UZF_SPLIT(-rchrate(I), RIN(3), ROUT(3))
    call UZF_SPLIT(-uzetrate(I), RIN(5), ROUT(5))
    ! Groundwater discharge is a saturated-zone outflow. It is reported
    ! in the groundwater budget and is not part of the unsaturated-zone balance.
    call UZF_SPLIT(-gwet(I), RIN(7), ROUT(7))
  end do
  if (DELT > 0.0d0) then
    UZBVL(1, :) = UZBVL(1, :) + RIN * DELT
    UZBVL(2, :) = UZBVL(2, :) + ROUT * DELT
  end if
  UZBVL(3, :) = RIN
  UZBVL(4, :) = ROUT
end subroutine UZF_ACCUM_BUDGET

subroutine UZF_SPLIT(Q, FLOWIN, FLOWOUT)
! Positive Q is an inflow. Negative Q is an outflow.
  implicit none
  double precision, intent(in) :: Q
  double precision, intent(inout) :: FLOWIN, FLOWOUT
  if (Q >= 0.0d0) then
    FLOWIN = FLOWIN + Q
  else
    FLOWOUT = FLOWOUT - Q
  end if
end subroutine UZF_SPLIT

subroutine UZF_WRITE_BUDGET(KSTP, KPER)
! Write the unsaturated-zone volumetric budget in the groundwater listing style.
  use GLOBAL, only: IOUT
  use GWFUZFMODULE, only: UZBVL
  implicit none
  integer, intent(in) :: KSTP, KPER
  integer :: L
  double precision :: TOTVIN, TOTVOT, TOTRIN, TOTROT
  double precision :: DIFFV, DIFFR, PDIFFV, PDIFFR, AVG
  character(len=16) :: LBL(7)
  character(len=17) :: VAL1, VAL2
  LBL(1) = '    INFILTRATION'
  LBL(2) = '      UZ STORAGE'
  LBL(3) = '     GW RECHARGE'
  LBL(4) = '   REJECTED INF.'
  LBL(5) = '           UZ ET'
  LBL(6) = '    GW DISCHARGE'
  LBL(7) = '           GW ET'
  write(IOUT, 260) KSTP, KPER
  write(IOUT, 265)
  TOTVIN = 0.0d0
  TOTRIN = 0.0d0
  do L = 1, 7
    if (L == 6) cycle
    TOTVIN = TOTVIN + UZBVL(1, L)
    TOTRIN = TOTRIN + UZBVL(3, L)
    call UZF_BDVAL(UZBVL(1, L), VAL1)
    call UZF_BDVAL(UZBVL(3, L), VAL2)
    write(IOUT, 275) LBL(L), VAL1, LBL(L), VAL2
  end do
  call UZF_BDVAL(TOTVIN, VAL1)
  call UZF_BDVAL(TOTRIN, VAL2)
  write(IOUT, 286) VAL1, VAL2
  write(IOUT, 287)
  TOTVOT = 0.0d0
  TOTROT = 0.0d0
  do L = 1, 7
    if (L == 6) cycle
    TOTVOT = TOTVOT + UZBVL(2, L)
    TOTROT = TOTROT + UZBVL(4, L)
    call UZF_BDVAL(UZBVL(2, L), VAL1)
    call UZF_BDVAL(UZBVL(4, L), VAL2)
    write(IOUT, 275) LBL(L), VAL1, LBL(L), VAL2
  end do
  call UZF_BDVAL(TOTVOT, VAL1)
  call UZF_BDVAL(TOTROT, VAL2)
  write(IOUT, 298) VAL1, VAL2
  DIFFV = TOTVIN - TOTVOT
  DIFFR = TOTRIN - TOTROT
  PDIFFV = 0.0d0
  PDIFFR = 0.0d0
  AVG = (TOTVIN + TOTVOT) * 0.5d0
  if (AVG /= 0.0d0) PDIFFV = 100.0d0 * DIFFV / AVG
  AVG = (TOTRIN + TOTROT) * 0.5d0
  if (AVG /= 0.0d0) PDIFFR = 100.0d0 * DIFFR / AVG
  call UZF_BDVAL(DIFFV, VAL1)
  call UZF_BDVAL(DIFFR, VAL2)
  write(IOUT, 299) VAL1, VAL2
  write(IOUT, 300) PDIFFV, PDIFFR
260 format(1X,/,2X,'UZF VOLUMETRIC BUDGET FOR ENTIRE MODEL AT END OF', &
    ' TIME STEP',I8,' IN STRESS PERIOD',I8,/,2X,87('-'))
265 format(1X,/,5X,'CUMULATIVE VOLUMES',6X,'L**3',7X, &
    'RATES FOR THIS TIME STEP',6X,'L**3/T',/,5X,18('-'),17X,24('-'), &
    //,11X,'IN:',38X,'IN:',/,11X,'---',38X,'---')
275 format(1X,3X,A16,' =',A17,6X,A16,' =',A17)
286 format(1X,/,12X,'TOTAL IN =',A,14X,'TOTAL IN =',A)
287 format(1X,/,10X,'OUT:',37X,'OUT:',/,10X,4('-'),37X,4('-'))
298 format(1X,/,11X,'TOTAL OUT =',A,13X,'TOTAL OUT =',A)
299 format(1X,/,12X,'IN - OUT =',A,14X,'IN - OUT =',A)
300 format(1X,/,1X,'PERCENT DISCREPANCY =',F15.2, &
    5X,'PERCENT DISCREPANCY =',F15.2,/)
end subroutine UZF_WRITE_BUDGET

subroutine UZF_BDVAL(VAL, TXT)
  implicit none
  double precision, intent(in) :: VAL
  character(len=17), intent(out) :: TXT
  double precision :: A
  A = abs(VAL)
  if (VAL /= 0.0d0 .and. (A >= 9.99999d11 .or. A < 0.1d0)) then
    write(TXT, '(1PE17.4)') VAL
  else
    write(TXT, '(F17.4)') VAL
  end if
end subroutine UZF_BDVAL

subroutine GWF2UZF1DA()
  use GWFUZFMODULE
  implicit none
  if (allocated(IUZFBND)) deallocate(IUZFBND)
  if (allocated(NODENUM)) deallocate(NODENUM)
  if (allocated(UZIDX)) deallocate(UZIDX)
  if (allocated(ISOLVE)) deallocate(ISOLVE)
  if (allocated(thtr)) deallocate(thtr, thts, thti, eps)
  if (allocated(extwc)) deallocate(extwc, ha, hroot, rootact, etact)
  if (allocated(uzspst)) deallocate(uzspst, uzthst, uzflst, uzdpst)
  if (allocated(nwavst)) deallocate(nwavst, nwav, ntrail)
  if (allocated(totflux)) deallocate(totflux, sinf, finf)
  if (allocated(pet)) deallocate(pet, petmax, extdp, extdpuz)
  if (allocated(finf_rej)) deallocate(finf_rej, gwet)
  if (allocated(uzfarea)) deallocate(uzfarea, cellarea)
  if (allocated(celtop)) deallocate(celtop, celbot, landtop)
  if (allocated(watab)) deallocate(watab, watabold)
  if (allocated(vks)) deallocate(vks, surfdep)
  if (allocated(surflux)) deallocate(surflux, surfluxbelow, surfseep, gwpet)
  if (allocated(landflag)) deallocate(landflag, ivertcon, wtbelow)
  if (allocated(pet_spec)) deallocate(pet_spec, extdp_spec, extwc_spec)
  if (allocated(ha_spec)) deallocate(ha_spec, hroot_spec, rootact_spec)
  if (allocated(wcnew)) deallocate(wcnew, wcold)
  if (allocated(rchrate)) deallocate(rchrate, gwdrate, rejrate, uzetrate, qstorate)
  if (allocated(uzth_iter)) deallocate(uzth_iter, uzdp_iter, uzfl_iter, uzsp_iter)
  if (allocated(uzth_et)) deallocate(uzth_et, uzdp_et, uzfl_et, uzsp_et)
  NUZF = 0
end subroutine GWF2UZF1DA

subroutine UZF_CELL_LOOP(RESET_STATE)
! Solve cells from land surface downward. Formulation restores waves.
! The budget call leaves the advanced waves in place.
  use GLOBAL
  use GWFBASMODULE, only: DELT
  use GWFUZFMODULE
  implicit none
  logical, intent(in) :: RESET_STATE
  integer :: II, I, N, JBELOW, IERR, ISS
  double precision :: HGWF, TRHS1, THCOF1, TRHS2, THCOF2
  double precision :: UZDERIV, DERIVGWET, WC, QFROM, TOTF
  double precision :: WATSAVE, RHS_PKG, HCOF, DERIV

  if (NUZF < 1) return
  ISS = 0
  if (ISSFLG(UZF_KPER) /= 0) ISS = 1
  QFROM = 0.0d0
  IERR = 0
  pet = petmax
  gwet = 0.0d0
  rchrate = 0.0d0
  gwdrate = 0.0d0
  rejrate = 0.0d0
  uzetrate = 0.0d0
  qstorate = 0.0d0

  do II = 1, NUZF
    I = ISOLVE(II)
    N = NODENUM(I)
    ! Dry groundwater cells still carry unsaturated waves. Their flux is
    ! passed downward and is added to the matrix only where IBOUND > 0.
    JBELOW = ivertcon(I)
    HGWF = HNEW(N)
    WATSAVE = watabold(I)
    TRHS1 = 0.0d0
    THCOF1 = 0.0d0
    TRHS2 = 0.0d0
    THCOF2 = 0.0d0
    UZDERIV = 0.0d0
    DERIVGWET = 0.0d0
    WC = 0.0d0
    TOTF = 0.0d0
    call solve(JBELOW, I, TOTF, IETFLG, ISS, ISEEPFLG, HGWF, QFROM, IERR, &
               RESET_STATE, TRHS1, THCOF1, UZDERIV, WC)
    if (IERR > 0) call USTOP('UZF NWAVESETS needs to be increased')
    if (IGWETFLG > 0) then
      call setgwpet(I)
      call simgwet(IGWETFLG, I, HGWF, TRHS2, THCOF2, DERIVGWET)
    end if
    if (IETFLG > 0 .and. JBELOW > 0) call setbelowpet(I, JBELOW)
    wcnew(I) = WC
    if (DELT > 0.0d0) then
      rchrate(I) = totflux(I) * uzfarea(I) / DELT
      uzetrate(I) = etact(I) * uzfarea(I) / DELT
    end if
    gwdrate(I) = surfseep(I)
    rejrate(I) = finf_rej(I) * uzfarea(I)
    qstorate(I) = get_storage_change(celtop(I), celbot(I), uzfarea(I), &
                                     WATSAVE, watab(I), wcold(I), wcnew(I), &
                                     thtr(I), DELT, ISS)
    if (RESET_STATE .and. IBOUND(N) > 0) then
      RHS_PKG = -TRHS1 + TRHS2
      HCOF = THCOF1 + THCOF2
      DERIV = UZDERIV + DERIVGWET
      RHS(N) = RHS(N) + RHS_PKG + DERIV * HNEW(N)
      AMAT(IA(N)) = AMAT(IA(N)) + HCOF + DERIV
    end if
  end do
end subroutine UZF_CELL_LOOP

subroutine UZF_ADD_BUDGET(RIN, ROUT, TEXT)
  use GWFBASMODULE, only: MSUM, VBVL, VBNM, DELT
  implicit none
  double precision, intent(in) :: RIN, ROUT
  character(len=*), intent(in) :: TEXT
  VBVL(1, MSUM) = VBVL(1, MSUM) + RIN * DELT
  VBVL(2, MSUM) = VBVL(2, MSUM) + ROUT * DELT
  VBVL(3, MSUM) = RIN
  VBVL(4, MSUM) = ROUT
  VBNM(MSUM) = TEXT
  MSUM = MSUM + 1
end subroutine UZF_ADD_BUDGET

subroutine UZF_BUILD_LINKS()
! Point each UZF cell at the active UZF cell directly below it.
  use GLOBAL
  use GWFUZFMODULE
  implicit none
  integer :: I, N, LAYER, NB, NA, II, JJ, IIS
  double precision :: TOPN, BELOWTOP
  landflag = 1
  ivertcon = 0
  if (IUNSTR == 0) then
    do I = 1, NUZF
      N = NODENUM(I)
      LAYER = (N - 1) / (NROW * NCOL) + 1
      if (LAYER < NLAY) then
        NB = N + NROW * NCOL
        if (NB >= 1 .and. NB <= NODES) then
          if (UZIDX(NB) > 0) ivertcon(I) = UZIDX(NB)
        end if
      end if
      if (LAYER > 1) then
        NA = N - NROW * NCOL
        if (NA >= 1) then
          if (UZIDX(NA) > 0) landflag(I) = 0
        end if
      end if
    end do
  else
    do I = 1, NUZF
      N = NODENUM(I)
      TOPN = TOP(N)
      BELOWTOP = -1.0d30
      do II = IA(N) + 1, IA(N + 1) - 1
        JJ = JA(II)
        IIS = JAS(II)
        if (IVC(IIS) /= 1) cycle
        if (JJ < 1 .or. JJ > NODES) cycle
        if (UZIDX(JJ) <= 0) cycle
        if (TOP(JJ) < TOPN - 1.0d-8) then
          if (TOP(JJ) > BELOWTOP) then
            BELOWTOP = TOP(JJ)
            ivertcon(I) = UZIDX(JJ)
          end if
        else if (TOP(JJ) > TOPN + 1.0d-8) then
          landflag(I) = 0
        end if
      end do
    end do
  end if
end subroutine UZF_BUILD_LINKS

subroutine UZF_BUILD_ORDER()
! Order cells so a cell is solved before the cell beneath it.
  use GWFUZFMODULE
  implicit none
  integer :: I, CHILD, QH, QT, NORDER
  integer, allocatable :: INDEG(:), QUEUE(:)
  if (allocated(ISOLVE)) deallocate(ISOLVE)
  allocate(ISOLVE(NUZF), INDEG(NUZF), QUEUE(NUZF))
  INDEG = 0
  do I = 1, NUZF
    CHILD = ivertcon(I)
    if (CHILD > 0) INDEG(CHILD) = INDEG(CHILD) + 1
  end do
  QH = 1
  QT = 0
  do I = 1, NUZF
    if (INDEG(I) == 0) then
      QT = QT + 1
      QUEUE(QT) = I
    end if
  end do
  NORDER = 0
  do while (QH <= QT)
    I = QUEUE(QH)
    QH = QH + 1
    NORDER = NORDER + 1
    ISOLVE(NORDER) = I
    CHILD = ivertcon(I)
    if (CHILD > 0) then
      INDEG(CHILD) = INDEG(CHILD) - 1
      if (INDEG(CHILD) == 0) then
        QT = QT + 1
        QUEUE(QT) = CHILD
      end if
    end if
  end do
  if (NORDER /= NUZF) call USTOP('UZF vertical connections contain a cycle')
end subroutine UZF_BUILD_ORDER

subroutine UZF_READ_INT(ANAME, INUNIT, IARR)
  use GLOBAL, only: IOUT, NCOL, NROW, NLAY, NODES, IUNSTR
  implicit none
  character(len=*), intent(in) :: ANAME
  integer, intent(in) :: INUNIT
  integer, intent(inout) :: IARR(NODES)
  character(len=24) :: ANAME24
  integer :: K, I, J, N
  integer, allocatable :: TEMP(:, :), TEMP1(:)
  ANAME24 = ANAME
  if (IUNSTR == 0) then
    allocate(TEMP(NCOL, NROW))
    do K = 1, NLAY
      call U2DINT(TEMP, ANAME24, NROW, NCOL, K, INUNIT, IOUT)
      do I = 1, NROW
        do J = 1, NCOL
          N = J + (I - 1) * NCOL + (K - 1) * NROW * NCOL
          IARR(N) = TEMP(J, I)
        end do
      end do
    end do
  else
    allocate(TEMP1(NODES))
    call U1DINT(TEMP1, ANAME24, NODES, 0, INUNIT, IOUT)
    IARR = TEMP1
  end if
end subroutine UZF_READ_INT

subroutine UZF_READ_REAL(ANAME, INUNIT, ARR)
  use GLOBAL, only: IOUT, NCOL, NROW, NLAY, NODES, IUNSTR
  implicit none
  character(len=*), intent(in) :: ANAME
  integer, intent(in) :: INUNIT
  double precision, intent(inout) :: ARR(NODES)
  character(len=24) :: ANAME24
  integer :: K, I, J, N
  real, allocatable :: TEMP(:, :), TEMP1(:)
  ANAME24 = ANAME
  if (IUNSTR == 0) then
    allocate(TEMP(NCOL, NROW))
    do K = 1, NLAY
      call U2DREL(TEMP, ANAME24, NROW, NCOL, K, INUNIT, IOUT)
      do I = 1, NROW
        do J = 1, NCOL
          N = J + (I - 1) * NCOL + (K - 1) * NROW * NCOL
          ARR(N) = TEMP(J, I)
        end do
      end do
    end do
  else
    allocate(TEMP1(NODES))
    call U1DREL(TEMP1, ANAME24, NODES, 0, INUNIT, IOUT)
    ARR = TEMP1
  end if
end subroutine UZF_READ_REAL

subroutine UZF_SAVE_WCAVG(KSTP, KPER)
! Write one cell-average water content for every node, on the same steps
! the output control file saves heads. UZF writes this file. The average
! is the unsaturated storage above the water table divided by that thickness.
! A cell that is fully saturated has no interval above the water table, so
! its saved value is the saturated water content.
  use GLOBAL, only: IOUT, NODES, NCOL, NROW, NLAY, IUNSTR, NODLAY, IDPOUT
  use GWFBASMODULE, only: IHEDUN, IOFLG, PERTIM, TOTIM
  use GWFUZFMODULE
  implicit none
  integer, intent(in) :: KSTP, KPER
  integer :: I, N, K, IC, IR, NSTRT, NNDLAY, IFIRST
  real, allocatable :: BUF(:)
  real, allocatable :: BLAY(:, :)
  real*8, allocatable :: BUF8(:)
  real*8, allocatable :: BLAY8(:, :)
  double precision :: THK
  character(len=16) :: TEXT
  if (IWCUN <= 0 .or. IHEDUN <= 0) return
  if (.not. allocated(IOFLG)) return
  IFIRST = 1
  do K = 1, NLAY
    if (IOFLG(K, 3) /= 0) IFIRST = 0
  end do
  if (IFIRST == 1) return
  TEXT = 'UZF CELLAVG WC  '
  allocate(BUF(NODES))
  BUF = 0.0
  do I = 1, NUZF
    THK = celtop(I) - max(celbot(I), watab(I))
    N = NODENUM(I)
    if (THK > 0.0d0) then
      BUF(N) = real(get_wcnew(I))
    else
      BUF(N) = real(thts(I))
    end if
  end do
  write(IOUT, '(1X,A,I5,A,I8,A,I8)') &
    'UZF CELL-AVERAGE WATER CONTENT SAVED ON UNIT ', IWCUN, &
    ' AT END OF TIME STEP ', KSTP, ', STRESS PERIOD ', KPER
  if (IUNSTR == 0) then
    allocate(BLAY(NCOL, NROW))
    if (IDPOUT == 1) allocate(BLAY8(NCOL, NROW))
    do K = 1, NLAY
      if (IOFLG(K, 3) == 0) cycle
      do IR = 1, NROW
        do IC = 1, NCOL
          N = IC + (IR - 1) * NCOL + (K - 1) * NROW * NCOL
          BLAY(IC, IR) = BUF(N)
        end do
      end do
      if (IDPOUT == 1) then
        BLAY8 = BLAY
        call ULASAV8(BLAY8, TEXT, KSTP, KPER, PERTIM, TOTIM, NCOL, NROW, K, IWCUN)
      else
        call ULASAV(BLAY, TEXT, KSTP, KPER, PERTIM, TOTIM, NCOL, NROW, K, IWCUN)
      end if
    end do
  else
    if (IDPOUT == 1) then
      allocate(BUF8(NODES))
      BUF8 = BUF
    end if
    do K = 1, NLAY
      if (IOFLG(K, 3) == 0) cycle
      NNDLAY = NODLAY(K)
      NSTRT = NODLAY(K - 1) + 1
      if (IDPOUT == 1) then
        call ULASAVU8(BUF8, TEXT, KSTP, KPER, PERTIM, TOTIM, NSTRT, &
                      NNDLAY, K, IWCUN, NODES)
      else
        call ULASAVU(BUF, TEXT, KSTP, KPER, PERTIM, TOTIM, NSTRT, &
                     NNDLAY, K, IWCUN, NODES)
      end if
    end do
  end if
  flush(IWCUN)
end subroutine UZF_SAVE_WCAVG

subroutine UZF_READ_WCAVG(TIFULL, TRFULL, TSFULL)
! Read the last cell-average water-content record written by UZF and use it
! as the initial water content. setwaves then places that content above the
! water table only.
  use GLOBAL, only: IOUT, NODES, NCOL, NROW, NLAY, IUNSTR, IDPOUT
  use GWFUZFMODULE, only: IWCRD, UZIDX
  implicit none
  double precision, intent(inout) :: TIFULL(NODES)
  double precision, intent(in) :: TRFULL(NODES), TSFULL(NODES)
  integer :: IOS, NREC, KSTP, KPER, N1, N2, ILAY, N, IC, IR, NAPPLY
  integer :: LASTK, LASTS
  real :: PERTIMS, TOTIMS, WMIN, WMAX
  real*8 :: PERTIM8, TOTIM8, W
  character(len=16) :: TEXT
  real, allocatable :: BUF(:)
  real*8, allocatable :: BUF8(:)
  real, allocatable :: BLAY(:, :)
  real*8, allocatable :: BLAY8(:, :)
  allocate(BUF(NODES))
  BUF = -1.0
  NREC = 0
  LASTK = 0
  LASTS = 0
  if (IUNSTR == 0) then
    allocate(BLAY(NCOL, NROW))
    if (IDPOUT == 1) allocate(BLAY8(NCOL, NROW))
  else if (IDPOUT == 1) then
    allocate(BUF8(NODES))
  end if
  do
    if (IDPOUT == 1) then
      read(IWCRD, iostat=IOS) KSTP, KPER, PERTIM8, TOTIM8, TEXT, N1, N2, ILAY
    else
      read(IWCRD, iostat=IOS) KSTP, KPER, PERTIMS, TOTIMS, TEXT, N1, N2, ILAY
    end if
    if (IOS /= 0) exit
    if (IUNSTR == 0) then
      if (N1 /= NCOL .or. N2 /= NROW .or. ILAY < 1 .or. ILAY > NLAY) &
        call USTOP('UZF water-content record does not match the grid')
      if (IDPOUT == 1) then
        read(IWCRD, iostat=IOS) ((BLAY8(IC, IR), IC=1, NCOL), IR=1, NROW)
        if (IOS /= 0) call USTOP('UZF water-content record is incomplete')
        BLAY = real(BLAY8)
      else
        read(IWCRD, iostat=IOS) ((BLAY(IC, IR), IC=1, NCOL), IR=1, NROW)
        if (IOS /= 0) call USTOP('UZF water-content record is incomplete')
      end if
      do IR = 1, NROW
        do IC = 1, NCOL
          N = IC + (IR - 1) * NCOL + (ILAY - 1) * NROW * NCOL
          BUF(N) = BLAY(IC, IR)
        end do
      end do
    else
      if (N1 < 1 .or. N2 > NODES .or. N2 < N1) &
        call USTOP('UZF water-content record does not match the grid')
      if (IDPOUT == 1) then
        read(IWCRD, iostat=IOS) (BUF8(N), N=N1, N2)
        if (IOS /= 0) call USTOP('UZF water-content record is incomplete')
        BUF(N1:N2) = real(BUF8(N1:N2))
      else
        read(IWCRD, iostat=IOS) (BUF(N), N=N1, N2)
        if (IOS /= 0) call USTOP('UZF water-content record is incomplete')
      end if
    end if
    NREC = NREC + 1
    LASTK = KPER
    LASTS = KSTP
  end do
  if (NREC < 1) call USTOP('UZF water-content file has no records')
  NAPPLY = 0
  WMIN = 0.0
  WMAX = 0.0
  do N = 1, NODES
    if (UZIDX(N) <= 0 .or. BUF(N) < 0.0) cycle
    W = dble(BUF(N))
    if (W < TRFULL(N)) W = TRFULL(N)
    if (W > TSFULL(N)) W = TSFULL(N)
    TIFULL(N) = W
    if (NAPPLY == 0) then
      WMIN = real(W)
      WMAX = real(W)
    else
      if (real(W) < WMIN) WMIN = real(W)
      if (real(W) > WMAX) WMAX = real(W)
    end if
    NAPPLY = NAPPLY + 1
  end do
  if (NAPPLY < 1) call USTOP('UZF water-content file has no UZF cells')
  write(IOUT, '(1X,A,I5)') &
    'UZF READ CELL-AVERAGE WATER CONTENT FROM UNIT ', IWCRD
  write(IOUT, '(1X,A,I8,A,I8)') &
    'LAST RECORD IS STRESS PERIOD ', LASTK, ' TIME STEP ', LASTS
  write(IOUT, '(1X,A,I8,A,1PG14.6,A,1PG14.6)') &
    'CELLS SET ABOVE THE WATER TABLE = ', NAPPLY, ' MIN = ', WMIN, ' MAX = ', WMAX
end subroutine UZF_READ_WCAVG
