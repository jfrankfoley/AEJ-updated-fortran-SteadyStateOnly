MODULE FUNCTIONS

USE PARAMS
USE GLOBALS
USE NUMERICAL_LIBRARIES   

IMPLICIT NONE

CONTAINS



!========================================================
FUNCTION TAX_FUN(y99)
!========================================================
! COMPUTES INCOME TAX 
!========================================================

REAL(prec):: y99
REAL(prec):: TAX_FUN

TAX_FUN = lam0 * ( y99 - (y99**(-lam1) + tauX )**(-1.0/lam1) ) 

ENDFUNCTION TAX_FUN



!========================================================
SUBROUTINE UTIL_CALC
!========================================================
! COMPUTES UTILITY GIVEN CONSUMPTION/LABOR CHOICE/HEALTH STATE
! griduC(1:Nc) AND griduL(1:Nl,1:Nh)
!========================================================

griduC = 0.0 ! INITIALIZATION

DO cc = 1,Nc

	cons = gridc(cc)
	
	griduC(cc) =  ( cons ** (one_sig*one_cchi) ) / one_sig 
		
ENDDO



griduCL = 0.0 ! INITIALIZATION

DO cc = 1,Nc

	cons = gridc(cc)
	
	griduCL(cc,1,:)  =  ( cons ** (one_sig*one_cchi) ) / one_sig   ! NO PARTICIPATION: lc=1, gridl(1)=0.0
    
    DO lc = 2,Nl
    	
	    lab = gridl(lc)
    		
	    DO hc = 1,Nh
        	    	
            temp =  1.0 - lab - disuP(hc)
        	griduCL(cc,lc,hc)  =  ( ( (cons ** one_cchi) * (temp**cchi) ) ** one_sig ) / one_sig 
    	 
        ENDDO ! hc
    	    
    ENDDO ! lc

ENDDO ! cc

ENDSUBROUTINE UTIL_CALC



!===============================================================
SUBROUTINE UTILB_CALC
!===============================================================
! COMPUTES BEQUEST UTILITY FOR EACH ASSET GRID FROM grida
!===============================================================
! 
! OUTPUT
! UTILB(1:Na): UTILITY OF LEAVING BEQUEST grida(1:Na)
!
!===============================================================
IMPLICIT NONE
!===============================================================


DO acc = 1,Na
    a = grida(acc)
    utilB(acc) = phiB1 * ( (a + phiB2) ** (one_cchi*one_sig) ) / one_sig   
ENDDO ! acc


ENDSUBROUTINE UTILB_CALC



!===============================================================
SUBROUTINE SS_CALC
!===============================================================
! COMPUTES SS BENEFIT FOR GIVEN SET OF PARAMETERS (THETAs/KINK)
!===============================================================
! INPUT
! THETA1/THETA2/THETA3 AND KINK1/KINK2
! grids(1:Ns) 
!
! OUTPUT
! ss_vec0(1:Ns)
!
!===============================================================
IMPLICIT NONE

REAL(prec):: aime
!===============================================================

ss_vec0 = 0.0 

DO sc = 1,Ns

	aime = grids(sc) 

	IF (aime<KINK1) THEN
		ss_vec0(sc) = THETA1 * aime
	ELSEIF (aime<KINK2) THEN
		ss_vec0(sc) = THETA1 * KINK1 + THETA2 * (aime - KINK1)
	ELSEIF (aime<KINK3) THEN
		ss_vec0(sc) = THETA1 * KINK1 + THETA2 * (KINK2 - KINK1) + THETA3 * (aime - KINK2)
	ELSE
		ss_vec0(sc) = THETA1 * KINK1 + THETA2 * (KINK2 - KINK1) + THETA3 * (KINK3 - KINK2) + THETA4 * (aime - KINK3)
	ENDIF

ENDDO ! sc

ENDSUBROUTINE SS_CALC


!========================================================
SUBROUTINE TAUCHEN(y,pi,piss,n,rhoz,sigmaz,mz)
!========================================================
! This subroutine discretizes an AR(1) process:  
! Z' = rhoz*Z + sigma0*epsilon
! where epsilon follows N(0,1).
!========================================================

! MAIN PROGRAM SHOULD CALL TAUCHEN WITH SIX ELEMENTS
! CALL TAUCHEN(y,pi,piss,n0,rho0,sigma0,m0), WHERE 
! [1] INPUT
! n0     (GRID NUMBER)
! rho0   (PERSISTENCE)
! sigma0 (**STANDARD DEVIATION** OF THE STANDARD NORMAL ERROR) (NOT VARIANCE)
! mz	 (RANGE OF THE GRIDS BETWEEN + - mz(STANDARD DEVIATION OF y))
!
! [2] OUTPUT
! y(n0)        (GRID)
! pi(n0,n0)    (TRANSITION MATRIX)
! piss(n0)     (STATIONARY DISTRIBUTION)

IMPLICIT NONE

!---------------------------------------------------------------------------------------
INTEGER,intent(in) :: n
REAL(prec),intent(in) :: rhoz, sigmaz
REAL(prec),intent(in) :: mz	! DETERMINES MAX-MIN 
							! + & - mz*STANDARD DEVIATION (ST DEV=sigmaz/sqrt(1-rhoz**2))
REAL(prec),dimension(n,n),intent(out) :: pi
REAL(prec),dimension(n), intent(out) :: y,piss
REAL(prec),dimension(n) :: piss0
		
INTEGER:: yc, tc, tcc
	
REAL(prec):: sigy, mu, upp, low, ystep
REAL(prec):: errtolT=0.00000001
INTEGER:: itermaxT=100000

!---------------------------------------------------------------------------------------
	
! Define the discrete states of the Markov chain
sigy = sigmaz/dsqrt(1.0d0-rhoz**2) ! STANDARD DEVIATION
	
y(n) = mz*sigy !*dlog(dble(n))
y(1) = -y(n)


ystep = (y(n)-y(1))/(dble(n)-1.0d0)

DO yc = 2,n-1		
	y(yc) = y(1) + ystep * (yc-1.0d0)
ENDDO
	
! COMPUTE THE TRANSITION MATRIX
	
DO tc = 1,n
		
	mu = rhoz*y(tc)
	upp = (y(2)+y(1))/2.0d0
	upp = (upp-mu)/sigmaz
	pi(tc,1) = DNORDF(upp)
	low = (y(n)+y(n-1))/2.0d0
	low = (low-mu)/sigmaz
	pi(tc,n) = 1.0d0-DNORDF(low)
		
	DO tcc = 2, n-1		
			
		low = (y(tcc-1)+y(tcc))/2.0
		upp = (y(tcc+1)+y(tcc))/2.0
		low = (low-mu)/sigmaz
		upp = (upp-mu)/sigmaz
		pi(tc,tcc) = DNORDF(upp)-DNORDF(low)
		
	ENDDO

ENDDO


!Makes sure that every row of the transition matrix adds up to one
DO tc = 1,n
	pi(tc,:)=pi(tc,:)/sum(pi(tc,:)) 
ENDDO

! Compute the stationary distribution
piss0 = 1.0/n
piss = piss0

DO i = 1,itermaxT
    DO tc = 1,n
        piss(tc) = SUM(piss0*pi(:,tc))
    ENDDO
    IF (SUM(ABS(piss0-piss)).lt.errtolT) EXIT
    piss0 = piss
ENDDO

ENDSUBROUTINE TAUCHEN




!========================================================
SUBROUTINE FIND_ACC
!========================================================
! FINDS NEAREST TWO GRID POINTS AND DISTANCE GIVEN apr
!========================================================
! 
! INPUT
! apr : ASSET TOMORROW
!
! OUTPUT
! acc1 : NEAREST GRID POINT S.T. grida(acc1).le.apr
! acc2 : acc1+1 (UNLESS acc = Na)
! dA   : PROBABILITY OF GOING TO acc2 (AND TO acc1 WITH PROBABILITY one_dA=1.0-dA)
!
!====================
! SPLIT apr INTO
! (1) acc1 w.p. 1-dA
! (2) acc2 w.p. dA
!====================
! 
!========================================================

IF (apr.ge.grida(Na)) THEN 
	
	acc1 = Na
	acc2 = Na
	dA	 = 0.0

ELSE
	DO acc1 = Na,1,-1
		IF (apr.ge.grida(acc1)) EXIT
	ENDDO 
	
	! FIX: Handle case where apr < grida(1)
	IF (acc1 .eq. 0) THEN
		acc1 = 1
		acc2 = 1
		dA = 0.0
	ELSE
		dA = (apr - grida(acc1))/grida_int(acc1) 
		acc2 = acc1 + 1
	ENDIF
ENDIF

one_dA = 1.0-dA

ENDSUBROUTINE FIND_ACC




!========================================================
SUBROUTINE FIND_SCC
!========================================================
! FINDS NEAREST TWO GRID POINTS AND DISTANCE 
! GIVEN PAST AVERAGE INCOME ssbal
!========================================================
! 
! INPUT
! ssbal : PAST AVERAGE INCOME 
!
! OUTPUT
! scc1 : NEAREST GRID POINT S.T. grids(scc1).le.ssbal
! scc2 : scc1+1 (UNLESS scc1 = Ns)
! dS   : PROBABILITY OF GOING TO scc2 (AND TO scc1 WITH PROBABILITY one_dS=1.0-dS)
!
!=======================
! SPLIT ssbal INTO
! (1) scc1 w.p. 1-dS
! (2) scc2 w.p. dS
!=======================

xS		= ssbal / REAL(ssINCR) + 1.0
xSi		= int(xS)
dS		= xS - xSi

IF (xSi.lt.Ns) THEN 
    scc1 = xSi
    scc2 = xSi+1
ELSE ! (xSi.eq.Ns)
    scc1 = Ns
    scc2 = Ns
ENDIF

one_dS = 1.0-dS

ENDSUBROUTINE FIND_SCC



!============================================================
SUBROUTINE FIND_SCC_REV
!============================================================
! FINDS NEAREST TWO GRID POINTS IN grids AND DISTANCE 
! GIVEN **BENEFIT** ssbal_REV 
! S.T.
! THE TWO POINTS SHALL IMPLY BENEFIT ssbal_REV (ON AVG)
!============================================================
! 
! INPUT
! ssbal_REV : SS BENEFIT 
!
! OUTPUT
! scc1 
! scc2 : scc1+1 (UNLESS scc1 = Ns)
! dS   : PROBABILITY OF GOING TO scc2 
!
!============================================================
! SPLIT INTO
! (1) scc1 w.p. 1-dS
! (2) scc2 w.p. dS
!============================================================
IMPLICIT NONE 
!============================================================
REAL(prec):: s0
!============================================================

IF (ssbal_REV.eq.0.0) THEN 
    dS   = 0.0
    scc1 = 1
    scc2 = 1
    GOTO 3232
ENDIF

s0      = ssbal_REV 


IF (s0.le.ss_K1) THEN 
    ssbal = s0 / THETA1
ELSEIF (s0.le.ss_K2) THEN 
    ssbal = KINK1 + (s0 - ss_K1) / THETA2   
ELSEIF (s0.le.ss_K3) THEN 
    ssbal = KINK2 + (s0 - ss_K2) / THETA3
ELSE  
    ssbal = KINK3 + (s0 - ss_K3) / THETA4
ENDIF



! NOW GIVEN THE AVERAGE INCOME (AIME) ssbal, FIND THE NEAREST TWO GRID POINTS
! scc1 AND scc2 (AND dS) IN grids(1:Ns)

!============================================
! BELOW IS THE SAME AS SUBROUTINE FIND_SCC
!============================================
! INPUT: ssbal
! OUTPUT: scc1 AND scc2 AND dS

xS		= ssbal / REAL(ssINCR) + 1.0
xSi		= int(xS)
dS		= xS - xSi

IF (xSi.eq.Ns) THEN 
    scc1 = Ns
    scc2 = Ns
ELSE
    scc1 = xSi
    scc2 = xSi+1
ENDIF

3232 CONTINUE

ENDSUBROUTINE FIND_SCC_REV




ENDMODULE FUNCTIONS