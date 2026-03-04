SUBROUTINE INITIAL

USE PARAMS
USE GLOBALS
USE FUNCTIONS
USE NUMERICAL_LIBRARIES   
 
IMPLICIT NONE


!==================================================
! [1] INITIAL GUESS FOR THE AGGREGATE VARIABLES
!==================================================

IF (ind_old.eq.0) THEN 

	KK0		= 2.5
	LL0		= 0.5
	tauX0	= 0.2
	beq0	= 0.1

ELSE

	OPEN(UNIT=10,FILE='INI_SS.txt')
	
	! BASIC PARAMETERS
	READ(10,*) KK0,LL0,tauX0,beq0,p_hi0

	CLOSE(10)

ENDIF


!==================================================
! [2] PARAMETERS CALIBRATED IN THE BENCHMARK
!==================================================

TFP     = 1.58 
beta0   = 0.991  
cchi    = 0.61 
phiB1   = 805.0 
disuP   = (/0.133,0.306/)  

one_cchi = 1.0 - cchi


gbeta = beta0   ! * (growthG ** (nu * onesig)) ! DEPENDS ON beta0 & nu
! ASSUME AWAY GROWTH FOR NOW




!=================================================================
! SET-UP FOR EXPERIMENT 
!=================================================================

! EARLY RETIREMENT AGE 62 IN THE BENCHMARK/PRIVATIZATION EXPERIMENTS (J1=43 BENCHMARK, 62 YEARS OLD)
J1 = 43

IF (ind_exp.eq.0) THEN 
    tauSS	= tauss_C     
ELSEIF (ind_exp.eq.1) THEN 
    tauSS   = 0.0
ELSEIF (ind_exp.eq.2) THEN 
    tauSS   = 0.5 * tauss_C
ELSEIF (ind_exp.eq.3) THEN 
    
    tauSS   = (1.0-0.2) * tauss_C

ELSEIF (ind_exp.eq.11) THEN 
    tauSS	= tauss_C
    J1 = 45
    ! =45 EARLY RETIREMENT AGE 64 YRS OLD
    ! =47 EARLY RETIREMENT AGE 66 YRS OLD
ENDIF
    


! GOVERNMENT EXPENDITURES FROM THE BENCHMARK
! TO BE COPIED FROM OUT_SS_summary.txt (AT THE BOTTOM)

IF (ind_GGfix.eq.1) THEN
    IF (ind_sv.eq.1) THEN 
        GGfix =  0.201454974261390    
    ELSEIF (ind_sv.eq.2) THEN
        GGfix =  0.176890211285779    
    ENDIF
ENDIF

lam2= 6.1581724977  



  


ENDSUBROUTINE INITIAL