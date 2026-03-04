MODULE PARAMS

IMPLICIT NONE

!===========================================================================================
! PRECISION OF REAL VARIABLES 
!===========================================================================================

INTEGER, PARAMETER:: prec = selected_real_kind(15,307)	


!===========================================================================================
! GRID SIZE
!===========================================================================================

! BNCHMARK (100/5/100/81/2/2)
INTEGER,PARAMETER:: Na		= 100 	! ASSET STATE GRID  
INTEGER,PARAMETER:: Ne		= 5	    ! LABOR SHOCKS
INTEGER,PARAMETER:: Ns		= 100  	! SS INCOME 
INTEGER,PARAMETER:: Nj		= 81 	! AGE FROM 20 to 90
INTEGER,PARAMETER:: Nh		= 2	    ! HEALTH STATUS (=1 GOOD, =2 BAD)
INTEGER,PARAMETER:: Ni		= 2	    ! HEALTH INSURANCE STATUS (=1 INSURED, =2 NOT INSURED)


INTEGER,PARAMETER:: Np		= 2	    ! PARTICIPATION STATE (=1 IF l>1, =2 IF l=2) (USED TO DEFINE gridm)
INTEGER,PARAMETER:: Nm		= 3	    ! MEDICAL EXPENDITURES PERCENTILES (60/35/5)
INTEGER:: J1		                ! --> DEFINED IN INITIAL.f90
INTEGER,PARAMETER:: J2		= 51	! RETIREMENT AGE (NO MORE WORK POSSIBLE) (51: REAL AGE 70)
INTEGER,PARAMETER:: NRA     = 47    ! NORMAL RETIREMENT AGE (47: REAL AGE 66) --> 49 FOR NRA EXPERIMENT
INTEGER,PARAMETER:: jMed    = 46    ! MEDICARE ELIGIBILITY AGE (46: REAL AGE 65)

! CHOICE GRID
INTEGER,PARAMETER:: Nl		= 13    ! LABOR CHOICE GRID 

INTEGER,PARAMETER:: Nc		= 1000	! CONSUMPTION CHOICE GRID 
INTEGER,PARAMETER::	intC	= 4  	! EVALUATION START WITH intC+1 POINTS


!===========================================================================================
! GRID SETUP 
!===========================================================================================

REAL(prec):: amin 		                ! MIN ASSETS : DEFINED IN GRID.f90
REAL(prec),PARAMETER:: amax  = 30.0		! MAX ASSETS
REAL(prec),PARAMETER:: curvA = 2.0d0    ! CURVATURE OF ASSETS GRID
INTEGER,PARAMETER:: NaNEG = 5           ! NUMBER OF ASSET GRID IN NEGATIVE NUMBERS

REAL(prec),PARAMETER:: lmax  = 0.6 		! LABOR 
										! SHOULDN'T BE TOO CLOSE TO 1.0 FOR COMPUTATION TO BE FEASIBLE 
REAL(prec),PARAMETER:: one_lmax = 1.0 - lmax 


REAL(prec),PARAMETER:: cmax  = 2.0		! MAX CONSUMPTION 
REAL(prec),PARAMETER:: cmin  = 0.0001	! MIN CONSUMPTION 
REAL(prec),PARAMETER:: curvC = 2.0d0	! CURVATURE OF CONSUMPTION GRID
									
REAL(prec):: smax                       ! SS BENEFIT 

REAL(prec),PARAMETER:: GDP_2008 = 47000.0 ! USED TO NORMALIZE p_med,kinc1/kinc2/ssbase/ETmax/cbar
REAL(prec),PARAMETER:: GDP_2006 = 44000.0 ! USED TO NORMALIZE MEDICAL EXPENDITURES


!===========================================================================================
! GOVERNMENT 
!===========================================================================================

REAL(prec),PARAMETER:: tauss_C	= 0.106		! SS TAX RATE 
REAL(prec):: tauss
REAL(prec),PARAMETER:: tauc		= 0.05		! CONSUMPTION TAX RATE
REAL(prec),PARAMETER:: onetauc  = 1.0 + tauc	
REAL(prec),PARAMETER:: Gratio	= 0.20		! GOVERNMENT EXPENDITURE TO GDP RATIO
REAL(prec),PARAMETER:: Dratio	= 0.40		! DEBT TO GDP RATIO

REAL(prec),PARAMETER:: theta1	= 0.90	    ! SOCIAL SECURITY REPLACEMENT RATE (SEGMENT 1)
REAL(prec),PARAMETER:: theta2	= 0.32	    ! SOCIAL SECURITY REPLACEMENT RATE (SEGMENT 2)
REAL(prec),PARAMETER:: theta3	= 0.15	    ! SOCIAL SECURITY REPLACEMENT RATE (SEGMENT 3)
REAL(prec),PARAMETER:: theta4   = 0.5       ! SOCIAL SECURITY REPLACEMENT RATE (SEGMENT 4) (HYPOTHETICAL PART TO ACCOUNT FOR BENEFIT ADJUSTMENT)


! SOCIAL SECURITY BEND POINTS (IN TERMS OF GDP PER CAPITA IN 2008)
REAL(prec),PARAMETER:: kink1	= 8532.0/GDP_2008       
REAL(prec),PARAMETER:: kink2	= 51456.0/GDP_2008      
REAL(prec),PARAMETER:: ssbase	= 102000.0/GDP_2008     
REAL(prec),PARAMETER:: kink3    = ssbase


! SOCIAL SECURITY EARNINGS TAX
REAL(prec),PARAMETER:: ETmax    = 13560.0/GDP_2008     
REAL(prec),PARAMETER:: tauET    = 0.5                   ! TAX ON EARNINGS ABOVE ETmax

! SOCIAL ASSISTANCE
REAL(prec),PARAMETER:: cbarD    = 3000.0
REAL(prec),PARAMETER:: cbar     = cbarD/GDP_2008    ! MINIMUM CONSUMPTION (MUST BE >gridc(1) )

! MEDICARE 
REAL(prec),PARAMETER:: kap_med	= 0.5			    ! MEDICARE EXPENDITURE COVERAGE RATIO
REAL(prec),PARAMETER:: p_med	= 1156.8/GDP_2008	! MEDICARE PREMIUM $96.4/m IN 2008
REAL(prec),PARAMETER:: tauMed	= 0.029			    ! MEDICARE TAX RATE
            
! INCOME TAX FUNCTION 
REAL(prec),PARAMETER:: lam0=0.258
REAL(prec),PARAMETER:: lam1=0.768
REAL(prec):: lam2 ! DEFINED IN INITIAL.f90 (USED IN EXPERIMENTS AS A PARAMETER)
            
                                                
!===========================================================================================
! PREFERENCE
!===========================================================================================

REAL(prec),PARAMETER:: sig = 4.0  
REAL(prec),PARAMETER:: one_sig = 1.0 - sig  

REAL(prec),PARAMETER:: gam = 3.0   
REAL(prec),PARAMETER:: one_gam = 1.0-gam
REAL(prec),PARAMETER:: phiB2 = 400000.0/GDP_2008


!===========================================================================================
! GROWTH RATES
!===========================================================================================

REAL(prec),PARAMETER:: growth	= 0.0 		            ! TFP GROWTH 
REAL(prec),PARAMETER:: Pgrowth_0= 0.011   		        ! POPULATION GROWTH FOR 2005 DEMOGRAPHICS
REAL(prec),PARAMETER:: Pgrowth_1= 0.001   		        ! POPULATION GROWTH FOR 2080 DEMOGRAPHICS
REAL(prec):: Pgrowth
REAL(prec),PARAMETER:: growthG  = 1.0 + growth		    ! GROSS GROWTH RATE OF **PER-CAPITA** OUTPUT 

REAL(prec):: PgrowthG != 1.0 + Pgrowth			! GROSS GROWTH RATE OF POPULATION (DEFINED IN GRID.f90) 
REAL(prec):: AgrowthG != growthG * PgrowthG	! GROSS GROWTH RATE OF **AGGREGATE** OUTPUT (DEFINED IN GRID.f90) 


!===========================================================================================
! CALIBRATION TARGET
!===========================================================================================

REAL(prec),PARAMETER:: KYtarget	= 2.5           ! K/Y RATIO --> BETA
REAL(prec),PARAMETER:: Htarget	= 0.33	        ! WORK HOURS --> nu
REAL(prec),PARAMETER:: XYtarget	= 0.25 	        ! INESTMENT/Y RATIO --> USED FOR delta
REAL(prec),PARAMETER:: Btarget	= 1.75 	        ! AVERAGE ASSETS OF HHLDS>AGE 75 TO THE ECONOMY'S AVERAGE --> phiB1
REAL(prec),PARAMETER:: part60Target  = 0.5      ! PARTICIPATION RATE IN 60s --> disuP(1)
REAL(prec),PARAMETER:: part60RTarget = 2.0      ! PARTICIPATION RATE RATIO IN 60s --> disuP(2)


!===========================================================================================
! PRODUCTION
!===========================================================================================

REAL(prec),PARAMETER:: alpha	= 0.36   			! CAPITAL SHARE
REAL(prec),PARAMETER:: delta	= XYtarget/KYtarget - growth - Pgrowth_0 - growth*Pgrowth_0

                    
!===========================================================================================
! HEALTH, MEDICAL EXPENDITURES AND HEALTH INSURANCE
!===========================================================================================
                               
REAL(prec),PARAMETER:: kap_hi	    = 0.7		! HEALTH INSURANCE EXPENDITURE COVERAGE RATIO     
REAL(prec),PARAMETER:: frac_hi	    = 0.7	    ! FRACTION OF YOUTH (AGE  20-64) COVERED BY HEALTH INSURANCE
REAL(prec),PARAMETER:: frac_h0      = 0.06      ! FRACTION OF **BAD** HEALTH AT AGE 20
    
REAL(prec),PARAMETER,DIMENSION(Nm):: gridmp=(/0.60,0.35,0.05/)   ! PERCENTILE DISTRIBUTION OF MEDICAL EXPENDITURES
                             
                               
!===========================================================================================
! CALIBRATED PARAMETERS  [SEE INITIAL.f90 FOR VALUES]
!===========================================================================================

REAL(prec):: TFP					! [1] TFP S.T. GDP PER CAPITA IS 1.0 
REAL(prec):: beta0					! [2] DISCOUNT FACTOR (NOT ACCOUNTING FOR GROWTH)
REAL(prec):: cchi				    ! [3] UTILITY WEIGHT ON LABOR DISUTILITY
REAL(prec):: phiB1         		    ! [4] UTILITY WEIGHT ON BEQUEST
REAL(prec),DIMENSION(Nh):: disuP    ! [5] COST OF PARTICIPATION 


REAL(prec),PARAMETER:: blim = 0.0   ! BORROWING LIMIT (MUST BE >=0)
REAL(prec),PARAMETER:: medp = 1.0   ! MEDICAL INFLATION
                                    ! =1.0 IN THE BENCHMARK
REAL(prec):: one_cchi



ENDMODULE PARAMS