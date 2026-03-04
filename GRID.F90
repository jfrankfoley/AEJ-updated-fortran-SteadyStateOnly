SUBROUTINE GRID
    
USE PARAMS
USE GLOBALS
USE FUNCTIONS
USE NUMERICAL_LIBRARIES   

IMPLICIT NONE

REAL(prec) :: rho,sigma2 ! VARIABLES NEEDED FOR TAUCHEN ROUTINE

REAL(prec):: m

REAL(prec),DIMENSION(Nj,Nh):: tempJH
REAL(prec):: mea0
REAL(prec),DIMENSION(Nj):: gridmJ


!===============================================================
! POPULATION GROWTH RATE
!===============================================================

IF (ind_sv.eq.1) THEN ! 2005 DEMOGRAPHICS
	Pgrowth = Pgrowth_0
ELSEIF (ind_sv.eq.2) THEN ! 2080 DEMOGRAPHICS 
	Pgrowth = Pgrowth_1  
ENDIF

PgrowthG = 1.0 + Pgrowth		    ! GROSS GROWTH RATE OF POPULATION
AgrowthG = growthG * PgrowthG		! GROSS GROWTH RATE OF **AGGREGATE** OUTPUT


!=================================================================
! SOCIAL SECURITY BENEFIT ADJUSTMENT FACTOR: ssadj(J1:J2)=(43:51)
!=================================================================

IF (J2.eq.51) THEN  ! MAX RETIREMENT AGE=51 (70 YEARS OLD, BENCHMARK) 

IF (J1.eq.43) THEN  ! ERA=43 (62 YRS OLD, BENCHMARK)
    ssadj(43) = 0.75    ! 62
    ssadj(44) = 0.80    ! 63
    ssadj(45) = 0.867   ! 64
    ssadj(46) = 0.933   ! 65
    ssadj(47) = 1.00    ! 66 NORMAL RETIREMENT AGE (NO ADJUSTMENT)
    ssadj(48) = 1.08    ! 67
    ssadj(49) = 1.16    ! 68
    ssadj(50) = 1.24    ! 69
    ssadj(51) = 1.32    ! 70
ELSEIF (J1.eq.45) THEN ! ERA=45 (64 YRS OLD)
    ssadj(45) = 0.867   ! 64
    ssadj(46) = 0.933   ! 65
    ssadj(47) = 1.00    ! 66 NORMAL RETIREMENT AGE (NO ADJUSTMENT)
    ssadj(48) = 1.08    ! 67
    ssadj(49) = 1.16    ! 68
    ssadj(50) = 1.24    ! 69
    ssadj(51) = 1.32    ! 70
ELSEIF (J1.eq.47) THEN 
    ssadj(47) = 1.00    ! 66 NORMAL RETIREMENT AGE (NO ADJUSTMENT)
    ssadj(48) = 1.08    ! 67
    ssadj(49) = 1.16    ! 68
    ssadj(50) = 1.24    ! 69
    ssadj(51) = 1.32    ! 70
ELSE 
    PRINT '(a)','WARNING!!'
    PRINT '(a,i5)','J1 IS',J1
    PRINT '(a)','ssadj MUST BE DEFINED @ GRID.f90'
ENDIF

ELSEIF (J2.eq.53) THEN ! MAX RETIREMENT AGE=53 (72 YEARS OLD)

! TO BE WRITTEN     
IF (J1.eq.43) THEN  ! ERA=43 (62 YRS OLD, BENCHMARK)
    ssadj(43) = 0.75    ! 62
    ssadj(44) = 0.80    ! 63
    ssadj(45) = 0.867   ! 64
    ssadj(46) = 0.933   ! 65
    ssadj(47) = 1.00    ! 66 NORMAL RETIREMENT AGE (NO ADJUSTMENT)
    ssadj(48) = 1.08    ! 67
    ssadj(49) = 1.16    ! 68
    ssadj(50) = 1.24    ! 69
    ssadj(51) = 1.32    ! 70
    ssadj(52) = 1.40    ! 71
    ssadj(53) = 1.48    ! 72
ENDIF

ENDIF ! J2.eq.51 OR NOT


!===============================================
! EXPERIMENT OF NRA CHANGE TO 49 (68 YRS OLD)
!===============================================

IF (NRA.ne.47) THEN 
    ssadj = ssadj/ssadj(49)
    PRINT '(a)','ssadj ADJUSTED BY AGE 68 (j=49) BENEFIT @ GRID.f90'
    PRINT '(a,i5,a,i5,a)','NRA IS',NRA,'(',NRA+19,')'
ENDIF



!================================================
! GROSS HEALTH EXPENDITURES: gridm0
!================================================

OPEN(UNIT=10,FILE='INPUT_expenditures_SM.txt') ! INTERPOLATED DATA (SMOOTH OVER AGES)


gridm0 = 0.0 ! INITIALIZATION
DO jc = 1,Nj
DO hc = 1,Nh
DO mc = 1,Nm
	READ(10,*) gridm0(jc,hc,mc) ! *GROSS* MEDICAL EXPENDITURES (RAW DATA IN US$ FROM 2006 MEPS)
ENDDO ! mc
ENDDO ! hc
ENDDO ! jc
CLOSE(10)

gridm0 = medp*gridm0

gridm0 = gridm0/GDP_2006 

!=============================================================================
! GENERATE GRID FOR STATES AND CHOICE
!=============================================================================

amin = - MAXVAL(gridm0) - 0.05 - blim*1.06
! MORE CONSERVATIVE THAN WHAT'S NECESSARY: -MAXVAL(gridm0) (+beq)
! ASSUMING THE INTEREST RATE OF 6% (AT MOST)


! GRID #1 TO #NaNEG < 0.0
! GRID #NaNEG+1 = 0.0
grida(1) = amin
DO ac = 2,NaNEG
    grida(ac) = grida(1) + REAL(ac-1.0)*(-amin)/REAL(NaNEG)
ENDDO 

DO ac = NaNEG+1,Na
	grida(ac)  = (amax-0.0)*(REAL(ac-NaNEG-1.0)/REAL(Na-NaNEG-1)) ** curvA
ENDDO

ac_zero = NaNEG+1




grida_int = 0.0 ! INITIALIZATION
DO ac =1,Na-1
	grida_int(ac) = grida(ac+1) - grida(ac)
ENDDO
! THIS IS USED IN SUBROUTINE FIND_ACC IN FUNCTIONS.f90


!========================================================
! GRID FOR CUMULATED INCOME THAT DETERMINES SS BENEFIT AND
! GRID FOR SS BENEFIT : ss_vec0
!========================================================

ss_K1     = THETA1 * KINK1
ss_K2     = ss_K1 + THETA2 * (KINK2 - KINK1)
ss_K3     = ss_K2 + THETA3 * (KINK3 - KINK2)

! MAXIMUM PAST INCOME STATE -> CORRESPONDS TO THE MAX BENEFIT = ssK3*ssadj(J2)
smax    = KINK3 + (ssadj(J2) - 1.0) * ss_K3 / THETA4
grids   = (/ ( ( FLOAT(i-1) * smax ) /FLOAT(Ns-1), i=1,Ns ) /) 
ssINCR  = smax / REAL(Ns-1)


! MAXIMUM BENEFIT (MAX PAST INCOME PLUS MAX ADJUSTMENT)
ss_max0    = ss_K3 + THETA4 * (smax  - KINK3) 



CALL SS_CALC    ! RETURNS ss_vec0(1:Ns)




!============================
! GRID FOR LABOR CHOICE
!============================

gridl = (/0.0,0.10,0.15,0.20,0.25,0.29,0.32,0.35,0.38,0.41,0.44,0.47,0.50/) 


!============================
! GRID FOR CONSUMPTION CHOICE
!============================

gridc(1) = cmin
DO cc = 2,Nc
	gridc(cc) = gridc(1) + ( cmax - cmin ) * ( (cc - 1.0) / (Nc - 1.0) ) ** curvC
ENDDO

gridATC = onetauc * gridc
! AFTER-TAX CONSUMPTION = ( 1.0 + tauc ) * c




!=================================================================
! TRANSFER GRID gridtr: DEPENDS ON cbar & grida
!=================================================================

DO ac = 1,Na
	gridtr(ac) = MAX(0.0,onetauc * cbar - grida(ac))
ENDDO


!=======================
! GRID FOR a + tr
!=======================

DO ac = 1,Na
	grida_tr(ac) = grida(ac) + gridtr(ac)
ENDDO




!================================
! gride and TRANSITION MATRIX
!================================

IF (Ne.gt.1) THEN

    rho    = 0.97
    sigma2 = 0.018**0.5 ! STANDARD DEVIATION 
    m      = 1.0  
    
    CALL TAUCHEN(gride,peta,pe_ss,Ne,rho,sigma2,m)
    ! INPUT: rho,sigma2,m,Ne
    ! OUTPUT: 
    ! gride(Ne)
    ! peta(Ne,Ne)
    ! pe_ss(Ne)
    
    gride = exp(gride)

ELSE

    gride = 1.0
    peta  = 1.0
    pe_ss = 1.0

ENDIF



!=============================================================================
! GENERATE AGE-EDUCATION EFFICIENCY GRID
!=============================================================================

OPEN(UNIT=11,FILE='INPUT_eff.txt')

grideff=0.0 ! INITIALIZATION
IF (J2.eq.51) THEN 
    DO jc=1,J2-1
	    READ(11,*) grideff(jc)
    ENDDO
ELSEIF (J2.eq.53) THEN ! MAX RETIREMENT AGE 72 
    DO jc=1,51-1
	    READ(11,*) grideff(jc)
    ENDDO
    grideff(52)=0.0
    grideff(53)=0.0    
ENDIF

CLOSE(11)





!=============================================================================
! SURVIVING PROBABILITIES 
!=============================================================================

IF (ind_sv.eq.1) THEN 
    OPEN(UNIT=13,FILE='INPUT_survH0.txt') ! SURVIVAL RATES OF 2005 (SSA) BY HEALTH STATUS (HRS)
ELSE
    OPEN(UNIT=13,FILE='INPUT_survH1.txt') ! SURVIVAL RATES OF 2080 (SSA) BY HEALTH STATUS (HRS)
ENDIF


sv = 0.0
DO hc = 1,Nh
DO jc = 1,Nj
	READ(13,*) sv(jc,hc)
ENDDO ! jc
ENDDO ! hc



!================================================
! HEALTH STATUS TRANSITION Ph(Nj,Nh,Nh)
!================================================

OPEN(UNIT=10,FILE='INPUT_health_TR.txt')

Ph = 0.0 ! INITIALIZATION
DO jc = 1,Nj
DO hc = 1,Nh
DO hcc = 1,Nh
	READ(10,*) Ph(jc,hc,hcc)
ENDDO ! hcc
ENDDO ! hc
ENDDO ! jc
CLOSE(10)


! KILL ROUNDING ERROR 
DO jc = 1,Nj
DO hc = 1,Nh
    Ph(jc,hc,:) = Ph(jc,hc,:)/SUM(Ph(jc,hc,:))
ENDDO ! hc
ENDDO ! jc



 
!==================================
! DISTRIBUTION BY AGE AND HEALTH 
!==================================

tempJH(1,1) = 1.0 - frac_h0    ! GOOD HEALTH AT AGE 1
tempJH(1,2) = frac_h0          ! BAD HEALTH AT AGE 1

DO jc = 1,Nj-1    
    DO hcc = 1,Nh
        tempJH(jc+1,hcc) = ( tempJH(jc,1)*Ph(jc,1,hcc)*sv(jc,1) + tempJH(jc,2)*Ph(jc,2,hcc)*sv(jc,2) ) / PgrowthG ! DISTRIBUTION OF HEALTH AT NEXT AGE
    ENDDO ! hcc
ENDDO ! jc

meaJH = tempJH/SUM(tempJH)





!================================
! DISTRIBUTION BY AGE 
!================================

DO jc = 1,Nj
	meaJ(jc) = SUM(meaJH(jc,:))
ENDDO





!================================================
! AGGREGATE HEALTH EXPENDITURES: MM
!================================================
MM = 0.0 ! INITIALIZATION
DO jc = 1,Nj
DO hc = 1,Nh
DO mc = 1,Nm
    MM = MM + gridm0(jc,hc,mc) * meaJH(jc,hc) * gridmp(mc)
ENDDO ! mc
ENDDO ! hc
ENDDO ! jc




!================================================
! HEALTH INSURANCE PREMIUM: p_hi
!================================================

IF (ind_old.eq.0) THEN ! NEED COMPUTE p_hi0: INITIAL GUESS FOR p_hi

    temp = 0.0 ! TOTAL HEALTH INSRUANCE COST (INITIALIZATION)

    DO jc = 1,jMed-1

        DO hc = 1,Nh
        DO mc = 1,Nm
            temp = temp + gridm0(jc,hc,mc) * kap_hi * frac_hi * meaJH(jc,hc) * gridmp(mc)
        ENDDO ! mc    
        ENDDO ! hc
        
    ENDDO ! jc

    temp0 = SUM(meaJ(1:jMed-1)) * frac_hi ! NUMBER OF PEOPLE COVERED BY HEALTH INSURANCE

    p_hi0 = temp/temp0

ENDIF ! ind_old.eq. 1 OR 0

p_hi = p_hi0



DO jc = 1,Nj
DO hc = 1,Nh
DO mc = 1,Nm

    IF (jc.ge.jMed) THEN
    
    	gridm(jc,hc,mc,1:Ni,1:Np) = gridm0(jc,hc,mc) * (1.0 - kap_med) + p_med
    
    ELSE
    
        ! ic=1/pc=1 COVERED/WORK 
        gridm(jc,hc,mc,1,1) = gridm0(jc,hc,mc)*(1.0 - kap_hi) + p_hi
        
        ! ic=1/pc=2 COVERED/NO WORK 
        gridm(jc,hc,mc,1,2) = gridm0(jc,hc,mc)*(1.0 - kap_hi)
        
        ! ic=2 NOT COVERED
        gridm(jc,hc,mc,2,1:Np) = gridm0(jc,hc,mc)        
    
    ENDIF ! jc >= OR < jMed 
     
ENDDO ! mc
ENDDO ! hc
ENDDO ! jc





!================================================
! DEFINE UTILITY FUNCTIONS
!================================================
CALL UTIL_CALC
CALL UTILB_CALC



ENDSUBROUTINE GRID 



