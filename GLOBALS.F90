MODULE GLOBALS

USE PARAMS

IMPLICIT NONE


!===========================================================================================
! DECISION RULES 
!===========================================================================================

INTEGER,DIMENSION(:,:,:,:,:,:),ALLOCATABLE::      cfun1_G,lfun1_G     ! CONSUMPTION/LABOR DECISION OF GROUP 1 (GRIDS)
INTEGER,DIMENSION(:,:,:,:,:,:),ALLOCATABLE::      cfun2A_G,lfun2A_G   ! CONSUMPTION/LABOR DECISION OF GROUP 2A (GRIDS)
INTEGER,DIMENSION(:,:,:,:,:,:),ALLOCATABLE::      cfun2B_G,lfun2B_G   ! CONSUMPTION/LABOR DECISION OF GROUP 2B (GRIDS)
INTEGER,DIMENSION(:,:,:,:),ALLOCATABLE::          cfun3_G      	    ! CONSUMPTION DECISION OF GROUP 3 (GRIDS)

INTEGER,DIMENSION(:,:,:,:,:,:),ALLOCATABLE::      bfun2B_G            ! BENEFIT CLAIM DECISION (=1 CLAIM, =2 NOT CLAIM)
REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE::   cfun1_L,lfun1_L     ! CONSUMPTION/LABOR DECISION OF GROUP 1 (LEVELS)
REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE::   cfun2A_L,lfun2A_L   ! CONSUMPTION/LABOR DECISION OF GROUP 2A (LEVELS)
REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE::   cfun2B_L,lfun2B_L   ! CONSUMPTION/LABOR DECISION OF GROUP 2B (LEVELS)
REAL(prec),DIMENSION(:,:,:,:),ALLOCATABLE::       cfun3_L      		! CONSUMPTION DECISION OF GROUP 3 (LEVELS)

 
!===========================================================================================
! VALUE FUNCTION 
!===========================================================================================

REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE::   vfun1		!  VALUE FUNCTION OF AGE GROUP 1
REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE::   vfun2A		!  VALUE FUNCTION OF AGE GROUP 2A (ALREADY CLAIMED BENEFIT)
REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE::   vfun2B		!  VALUE FUNCTION OF AGE GROUP 2B (NOT YET CLAIMED BENEFIT)
REAL(prec),DIMENSION(:,:,:,:),ALLOCATABLE::       vfun3		!  VALUE FUNCTION OF AGE GROUP 3


!===========================================================================================
! OTHER OUTCOME FUNCTIONS
!===========================================================================================

REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE::	    ssfun2A		! SOCIAL SECURITY BENEFIT (AGE GROUP 2A)
REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE::     ssfun2B		! SOCIAL SECURITY BENEFIT (AGE GROUP 2B)
REAL(prec),DIMENSION(:,:,:,:),ALLOCATABLE::	        ssfun3		! SOCIAL SECURITY BENEFIT (AGE GROUP 3)

REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE::	sstaxfun1	! SOCIAL SECURITY TAX PAYMENT (AGE GROUP 1)
REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE::	sstaxfun2A	! SOCIAL SECURITY TAX PAYMENT (AGE GROUP 2A)
REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE::	sstaxfun2B	! SOCIAL SECURITY TAX PAYMENT (AGE GROUP 2B)

REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE:: ytaxfun1	    ! INCOME TAX (AGE GROUP 1)
REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE::	ytaxfun2A	    ! INCOME TAX (AGE GROUP 2A)
REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE::	ytaxfun2B	    ! INCOME TAX (AGE GROUP 2B)
REAL(prec),DIMENSION(:,:,:,:),ALLOCATABLE::	    ytaxfun3	    ! INCOME TAX (AGE GROUP 3)

REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE:: lincfun1	! GROSS LABOR INCOME (AGE GROUP 1)
REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE::	lincfun2A	! GROSS LABOR INCOME (AGE GROUP 2A)
REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE::	lincfun2B	! GROSS LABOR INCOME (AGE GROUP 2B)

REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE:: kfun1	    ! RENT SAVING (AGE GROUP 1)
REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE::	kfun2A	    ! RENT SAVING (AGE GROUP 2A)
REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE::	kfun2B	    ! RENT SAVING (AGE GROUP 2B)
REAL(prec),DIMENSION(:,:,:,:),ALLOCATABLE::	    kfun3	    ! RENT SAVING (AGE GROUP 3)

REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE:: kincfun1	! GROSS CAPITAL INCOME (AGE GROUP 1)
REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE::	kincfun2A	! GROSS CAPITAL INCOME (AGE GROUP 2A)
REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE::	kincfun2B	! GROSS CAPITAL INCOME (AGE GROUP 2B)
REAL(prec),DIMENSION(:,:,:,:),ALLOCATABLE::	    kincfun3	! GROSS CAPITAL INCOME (AGE GROUP 3)

REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE:: lefun1		! LABOR EFFICIENCY UNITS (AGE GROUP 1)
REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE:: lefun2A     ! LABOR EFFICIENCY UNITS (AGE GROUP 2A)
REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE:: lefun2B     ! LABOR EFFICIENCY UNITS (AGE GROUP 2B)

REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE::	beqfun1		! BEQUESTS TO LEAVE (AGE GROUP 1)
REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE::	beqfun2A	! BEQUESTS TO LEAVE (AGE GROUP 2A)
REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE::	beqfun2B	! BEQUESTS TO LEAVE (AGE GROUP 2B)
REAL(prec),DIMENSION(:,:,:,:),ALLOCATABLE::	    beqfun3		! BEQUESTS TO LEAVE (AGE GROUP 3)

REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE:: ETpenfun2A   ! PAYMENT FOR EARNING TEST (IF WORK AFTER CLAIMING BENEFIT)
REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE:: ETpenfun2B  

REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE::	trfun1		! SOCIAL ASSISTANCE (AGE GROUP 1)
REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE::	trfun2A		! SOCIAL ASSISTANCE (AGE GROUP 2A)
REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE::	trfun2B		! SOCIAL ASSISTANCE (AGE GROUP 2B)
REAL(prec),DIMENSION(:,:,:,:),ALLOCATABLE::	    trfun3		! SOCIAL ASSISTANCE (AGE GROUP 3)



!===========================================================================================
! DISTRIBUTION 
!===========================================================================================

REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE::   mea1	   
REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE::   mea2A     
REAL(prec),DIMENSION(:,:,:,:,:,:),ALLOCATABLE::   mea2B  
REAL(prec),DIMENSION(:,:,:,:),ALLOCATABLE::       mea3  

REAL(prec),DIMENSION(Nj)::	    meaJ
REAL(prec),DIMENSION(Nj,Nh)::	meaJH


!===========================================================================================
! GRIDS 
!===========================================================================================

REAL(prec),DIMENSION(Na)::    grida		    ! ASSET STATE LEVELS
REAL(prec),DIMENSION(Nc)::	  gridc,gridATC	! CONSUMPTION CHOICE LEVELS (BEFORE/AFTER TAX)
REAL(prec),DIMENSION(Nl)::    gridl		    ! LABOR CHOICE LEVELS
REAL(prec),DIMENSION(Ne)::    gride		    ! LABOR SHOCK SUPPORT
REAL(prec),DIMENSION(Nj)::    grideff	    ! AGE-EDUCATION EFFICIENCY PROFILE
REAL(prec),DIMENSION(Ns)::    grids		    ! SOCIAL SECURITY BALANCE STATE LEVELS

REAL(prec),DIMENSION(Ns)::    ss_vec0       ! SOCIAL SECURITY BENEFIT (ORIGINAL GRID)  
REAL(prec),DIMENSION(Ns)::    ss_vec

REAL(prec),DIMENSION(Na)::    gridtr	    ! TRANSFER
REAL(prec),DIMENSION(Na)::    grida_tr	    ! ASSET + TRANSFER

REAL(prec),DIMENSION(Na-1)::  grida_int	    ! ASSET GRID INTERVALS

REAL(prec),DIMENSION(Nc)::      griduC		        ! UTILITY OF CONSUMPTION IN GRID

REAL(prec),DIMENSION(Nc,Nl,Nh):: griduCL



!===========================================================================================
! INCREMENTS (SIZE OF INTERVAL)
!===========================================================================================

REAL(prec):: ssINCR  ! DEFINED IN GRID.f90


!===========================================================================================
! DEMOGRAPHICS/SURVIVING PROB
!===========================================================================================

REAL(prec),DIMENSION(Nj,Nh):: sv	    ! COND/UNCOND SURVIVING RATES 
									    ! sv(j) IS PROB OF SURVIVING TILL j+1 COND ON ALIVE AT j


!===========================================================================================
! LABOR PRODUCTIVITY
!===========================================================================================

REAL(prec),DIMENSION(Ne,Ne):: Peta	! PRODUCTIVITY TRANSITION MATRIX
REAL(prec),DIMENSION(Ne)::    Pe_ss	! STATIONARY DISTRIBUTIN OF LABOR PRODUCTIVITY


!===========================================================================================
! HEALTH STATUS, MEDICAL EXPENDITURES, HEALTH INSURANCE
!===========================================================================================

REAL(prec),DIMENSION(Nj,Nh,Nh)::    Ph	        ! HEALTH STATUS TRANSITION MATRIX
REAL(prec),DIMENSION(Nj,Nh,Nm)::    gridm0	    ! *GROSS* MEDICAL EXPENDITURES BY AGE/HEALTH STATUS/PERCENTILE
REAL(prec),DIMENSION(Nj,Nh,Nm,Ni,Np):: gridm       ! *NET* MEDICAL EXPENDITURES 
REAL(prec):: p_hi,p_hi0,p_hi1                   ! HEALTH INSURANCE PREMIUM (EQUILIBRIUM OBJECT)


!===========================================================================================
! GOVERNMENT 
!===========================================================================================

REAL(prec):: tauX,tauX0					! TAX PARAMETER (INITIAL GUESS, NEW GUESS)			
REAL(prec),ALLOCATABLE:: ssadj(:)       ! SOCIAL SECURITY ADJUSTMENT DEPENDING ON THE INITIAL CLAIM YEAR
REAL(prec):: ETpen                      ! EARNINGS TEST PENALTY (TAX AMOUNT ON SS)
REAL(prec):: maxETpen,maxWinc

REAL(prec):: ss_K1,ss_K2,ss_K3 
REAL(prec):: ss_max0,ss_max  


!===========================================================================================
! PREFERENCE
!===========================================================================================

REAL(prec):: gbeta						! GROWTH-ADJUSTED DISCOUNT RATE
REAL(prec):: beta_sv 
REAL(prec):: beta_sv_B

REAL(prec),DIMENSION(Na):: utilB       ! UTILITY OF LEAVING BEQUEST grida(1:Na) 


!===========================================================================================
! AGGREGATE VARIABLES
!===========================================================================================

REAL(prec):: KK,KK0,KK1
REAL(prec):: LL,LL0,LL1
REAL(prec):: YY,GG,DD,CCC,AA,MM
REAL(prec):: Grev,Gsp,MEDsp
REAL(prec):: YTrev,Crev,SSrev,MEDrev,ETrev
REAL(prec):: SSsp
REAL(prec):: r,w
REAL(prec):: GIR				
REAL(prec):: beq,beq0,beq1
REAL(prec):: avgHour			! AVERAGE HOURS OF WORK AMONG WORKERS
REAL(prec):: avgLabInc			! AVERAGE LABOR INCOME AMONG WORKERS
REAL(prec):: GGfix
REAL(prec):: TRsp
REAL(prec):: aratio75           


!===========================================================================================
! OTHER TEMPORARY VARIABLES
!===========================================================================================

REAL(prec):: e,eff
REAL(prec):: cons
REAL(prec):: lab,a
REAL(prec):: k0,x0,z0
REAL(prec):: ss,ssbal,sstax,ss_pr,ssbal_REV
REAL(prec):: winc,wage0,sswinc,tax0
REAL(prec):: kinc
REAL(prec):: wmax
REAL(prec):: vtempINT,vtempL,vtempE(Ne)
INTEGER:: cmax_G,lmax_G,ltemp_G
INTEGER:: cskip
REAL(prec):: cskipR
INTEGER:: cc,cc0
REAL(prec):: tr 
INTEGER:: cc_min
REAL(prec):: apr0,apr
REAL(prec):: utilB0
REAL(prec):: vpr0
REAL(prec):: prm
REAL(prec):: vmax_BA,vmax_BB
INTEGER:: cmax_G_BA,cmax_G_BB
INTEGER:: lmax_G_BA,lmax_G_BB
REAL(prec):: vtempC,ctemp_G
REAL(prec):: utilL0     



!===========================================================================================
! FIND TWO GRIDS IN grida(1:Na) AROUND A GIVEN ASSET LEVEL
!===========================================================================================

REAL(prec)::	dA,one_dA
INTEGER::		acc1,acc2
 
 
!===========================================================================================
! FIND TWO GRIDS IN grids(1:Ns) AROUND A GIVEN SS BALANCE
!===========================================================================================

REAL(prec)::	xS,dS,one_dS
INTEGER::       xSi
INTEGER::		scc1,scc2
INTEGER::		scc1x,scc2x


!===========================================================================================
! INDICATORS (INTEGER)
!===========================================================================================

INTEGER:: i,j
INTEGER:: jc,ac,ec,sc,hc,ic,mc,pc
INTEGER:: acc,ecc,scc,hcc,icc,lc
INTEGER:: ind,ind2
INTEGER:: ind_exp,ind_GGfix,ind_sv
INTEGER:: ind_PE
INTEGER:: ind_calibrate
INTEGER:: ind_old
INTEGER:: ac_zero


!===========================================================================================
! MISC VARIABLES
!===========================================================================================

REAL(prec):: temp,temp0,temp1,temp2,tempW
REAL(prec),DIMENSION(Nh):: tempH
INTEGER:: tempI,tempN




ENDMODULE GLOBALS
