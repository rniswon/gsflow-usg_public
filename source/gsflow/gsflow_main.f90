      PROGRAM GSFLOW_MAIN
!***********************************************************************
! PRMS main that controls time loop
!***********************************************************************
      USE PRMS_CONSTANTS, ONLY: RUN, DECL, INIT, CLEAN, SETDIMENS, GSFLOW
      USE PRMS_MODULE, ONLY: Number_timesteps, Model
      use GLOBAL, only: NSTP, NPER
      IMPLICIT NONE
      EXTERNAL :: gsflow_prms
! Local Variables
      INTEGER :: i
!***********************************************************************
      CALL gsflow_prms(SETDIMENS)

      CALL gsflow_prms(DECL)

      CALL gsflow_prms(INIT)
      if ( MODEL==gsflow) then
        if (NSTP(NPER) < Number_timesteps) then
          print *, 'WARNING, number of time steps specified in Control File > in DISU File'
          print *, '         number of time steps set to NSTP(NPER)'
          print *, '         Number_timesteps from Control File:', Number_timesteps
          print *, '         From DISU File, NPER:', NPER, ' NSTP(NPER):', NSTP(NPER)
          Number_timesteps = NSTP(NPER)
        endif
      endif
      DO i = 1, Number_timesteps
        CALL gsflow_prms(RUN)
      ENDDO

      CALL gsflow_prms(CLEAN)

      END PROGRAM GSFLOW_MAIN
