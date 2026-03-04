PROGRAM MAIN
                
USE PARAMS
USE GLOBALS
USE FUNCTIONS              
USE NUMERICAL_LIBRARIES   

IMPLICIT NONE

! INCLUDE 'link_fnl_static.h'
! DEC$ OBJCOMMENT lib:"libguide.lib"


! OPEN (UNIT=0, carriagecontrol='fortran') 

! STEADY STATE COMPUTATION 
ind_old = 1
	! INITIAL GUESSES FOR (K / L / tauX / beq)
	! = 0 FROM THE GENERIC INITIAL GUESS (SEE INITIAL.f90 FOR VALUES)
	! = 1 USE THE GUESS FROM THE PREVIOUS ITERATION SAVED IN 'INI_SS.txt'

ind_sv = 1
	! = 1 SURVIVING RATES OF 2005
	! = 2 SURVIVING RATES OF 2080
	
ind_GGfix = 0
    ! = 0 IF GG = YY * Gratio
    ! = 1 IF USING FIXED GG (USE VALUE WRITTEN IN INITIAL.f90)
    
ind_EXP = 0
	! BENCHMARK OR POLICY EXPERIMENT
    ! = 0  BENCHMARK 
    ! = 11 EARLY RETIREMENT AGE 64/66 (SET THE AGE J1 IN INITIAL.f90)
    ! NRA CHANGE (SET ind_exp=0) (1) CHANGE NRA IN PARAMS.f90 TO 49 (REAL AGE 68) AND
    !                            (2) CHECK ADJUSTMENT OF ssadj COMMAND IN GRID.f90 
    
ind_PE = 0
    ! = 1 PARTIAL EQUILIBRIUM USING FIXED INTEREST RATE AND/OR WAGE 
    !     (MUST SET THEM IN EVALUATE.f90)
    ! = 0 OTHERWISE (DEFAULT)
    !     (BENCHMARK: GENERAL EQ)

ind_calibrate = 0
    ! = 1 RUN THE INTERNAL CALIBRATION STEP EACH ITERATION
    ! = 0 HOLD CALIBRATED PARAMETERS FIXED (STEADY-STATE ONLY MODE)

!=============================================
! INITIAL GUESS
!=============================================

CALL INITIAL ! MUST COME BEFORE GRID

CALL ALLOCATION ! ALLOCATE VECTORS ONCE J1 (ERA) IS DEFINED IN INITIAL.f90


!=============================================
! SETUP FOR GRIDS, etc
!=============================================

CALL GRID


!=============================================
! COMPUTE THE STEADY STATE 
!=============================================

CALL EVALUATE



ENDPROGRAM MAIN
