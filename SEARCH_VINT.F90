MODULE SEARCH_VINT

USE PARAMS
USE GLOBALS
USE FUNCTIONS
USE NUMERICAL_LIBRARIES   

IMPLICIT NONE

CONTAINS

! NUMBERS ARE BASED ON AGE GROUPS
! [AGE GROUP 3] FULLY RETIRED
!               -- VINT_3
! [AGE GROUP 2] CAN WORK & CAN CLAIM SS BENEFIT
!               [ALREADY CLAIMED BENEFIT: scc=sc]
!	            -- VINT_2A_R (AGE J2-1)
!	            -- VINT_2A 
!               [NOT YET CLAIMED BENEFIT: GROUP B TODAY]
!	            -- VINT_2BA_R & VINT_2BB_R (AGE J2-1)
!	            -- VINT_2BA & VINT_2BB
! [AGE GROUP 1] WORK
!               -- VINT_1R (AGE J1-1)
!               -- VINT_1



!=========================================================
SUBROUTINE VINT_3
!=========================================================
! [AGE GROUP 3]
! INTERPOLATE VALUE FUNCTION
!=========================================================
!
! [INPUT]
! CHOICE: apr0
! STATES: jc,sc (DO NOT CHANGE, scc=sc)
! 
! [OUTPUT]
! vpr0 AND utilB0 
! 
!======================================================
IMPLICIT NONE
!======================================================

! acc1 (wp 1.0-dA) AND acc2 (wp dA)

utilB0  = 0.0 ! INITIALIZATION: BEQUEST UTILITY (WHEN NOT SURVIVING)
vpr0    = 0.0 ! INITIALIZATION: VALUE TOMORROW (WHEN SURVIVING) 

DO mc = 1,Nm
	
    prm = gridmp(mc)
    apr = apr0 - gridm(jc,hc,mc,1,1)
	    
    CALL FIND_ACC 
    ! INPUT: apr
    ! OUTPUT: acc1 (wp one_dA=1.0-dA) AND acc2 (wp dA)

	DO hcc = 1,Nh
	
	    temp = one_dA * vfun3(jc+1,acc1,hcc,sc)   + dA * vfun3(jc+1,acc2,hcc,sc) 
	                
	    vpr0 = vpr0 + Ph(jc,hc,hcc) * prm * temp
	    
	ENDDO ! hcc
	
	utilB0  = utilB0 + prm * (one_dA * utilB(acc1) + dA * utilB(acc2))

ENDDO ! mc

  

ENDSUBROUTINE VINT_3



!=========================================================
SUBROUTINE VINT_2A_R
!=========================================================
! [AGE GROUP 2A]
! AGE jc = J2-1 (ONE YEAR BEFORE FULL RETIREMENT)
! ALREADY CLAIMED BENEFIT (scc=sc)
!=========================================================
!
! [INPUT]
! CHOICE: apr0
! STATES: jc,hc,sc (NOTE: scc=sc)
!         icc (TODAY'S INSURANCE COVERAGE: BASED ON lc CHOICE)  
!         pc (TODAY'S PARTICIPATION CHOICE)
! 
! [OUTPUT]
! vpr0 AND utilB0
! 
!======================================================
IMPLICIT NONE
!======================================================

! acc1 (wp 1.0-dA) AND acc2 (wp dA)

utilB0  = 0.0 ! INITIALIZATION: BEQUEST UTILITY (WHEN NOT SURVIVING)
vpr0    = 0.0 ! INITIALIZATION: VALUE TOMORROW (WHEN SURVIVING)
	
DO mc = 1,Nm

	prm	= gridmp(mc)  
	apr = apr0 - gridm(jc,hc,mc,icc,pc)
				
    CALL FIND_ACC
        ! INPUT: apr
        ! OUTPUT: acc1 (wp one_dA=1.0-dA) AND acc2 (wp dA)
 
    DO hcc = 1,Nh

        temp = one_dA * (1.0-dS) * vfun3(jc+1,acc1,hcc,scc1)   + dA * (1.0-dS) * vfun3(jc+1,acc2,hcc,scc1) &
             + one_dA *      dS  * vfun3(jc+1,acc1,hcc,scc2)   + dA *      dS  * vfun3(jc+1,acc2,hcc,scc2) 
  
        vpr0 = vpr0 + prm * Ph(jc,hc,hcc) * temp
    
    ENDDO ! hcc
    
    utilB0 = utilB0 + prm * (one_dA * utilB(acc1) + dA * utilB(acc2))

ENDDO ! mc


ENDSUBROUTINE VINT_2A_R




!======================================================
SUBROUTINE VINT_2A
!======================================================
! [AGE GROUP 2A]
! AGE jc = 1:J2-2 
! ALREADY CLAIMED SS : sc=scc 
!======================================================
!
! [INPUT]
! CHOICE: apr0
! STATES: jc,hc,sc (NOTE: scc=sc)
!         icc (TODAY'S INSURANCE COVERAGE & TOMORROW'S INSURANCE STATE: BASED ON lc CHOICE)  
!         pc (TODAY'S PARTICIPATION CHOICE)
! 
! [OUTPUT]
! vpr0 AND utilB0 
!
!======================================================
IMPLICIT NONE
!======================================================
REAL(prec),DIMENSION(Ne):: vpr0_E
REAL(prec),DIMENSION(Ne):: utilB0_E

! INITIALIZATION
vpr0_E   = 0.0 
utilB0_E = 0.0

DO mc = 1,Nm

    prm	= gridmp(mc)  
	apr = apr0 - gridm(jc,hc,mc,icc,pc)
    				
    CALL FIND_ACC
        ! INPUT: apr
        ! OUTPUT: acc1 (wp one_dA=1.0-dA) AND acc2 (wp dA)
    
    DO ecc = 1,Ne
     
        DO hcc = 1,Nh

            temp = one_dA * (1.0-dS) * vfun2A(jc+1,acc1,ecc,hcc,ic,scc1)   + dA * (1.0-dS) *  vfun2A(jc+1,acc2,ecc,hcc,ic,scc1) &
                 + one_dA *      dS  * vfun2A(jc+1,acc1,ecc,hcc,ic,scc2)   + dA *      dS  *  vfun2A(jc+1,acc2,ecc,hcc,ic,scc2) 
        
            vpr0_E(ecc) = vpr0_E(ecc) + prm * Ph(jc,hc,hcc) * temp
        
        ENDDO ! hcc        
        
        utilB0_E(ecc) = utilB0_E(ecc) + prm * (one_dA * utilB(acc1) + dA * utilB(acc2))

    ENDDO ! ecc

ENDDO ! mc


! INITIALIZATION
vpr0   = 0.0
utilB0 = 0.0
DO ecc = 1,Ne
	vpr0   = vpr0   + Peta(ec,ecc) * vpr0_E(ecc)
	utilB0 = utilB0 + Peta(ec,ecc) * utilB0_E(ecc)
ENDDO


ENDSUBROUTINE VINT_2A




!=========================================================
SUBROUTINE VINT_2BA_R
!=========================================================
! [AGE GROUP 2]
! AGE jc = J2-1 (ONE YEAR BEFORE FULL RETIREMENT)
! NOT CLAIMED BENEFIT BEFORE (GROUP B TODAY)
! CLAIM BENEFIT TODAY (NO REFORM UNCERTAINTY) (GROUP A TOMORROW)
!=========================================================
!
! [INPUT]
! CHOICE: apr0
! STATES: jc,hc
!         icc (TODAY'S INSURANCE COVERAGE: BASED ON lc CHOICE) 
!         pc (TODAY'S PARTICIPATION CHOICE)
!         scc1,scc2,dS (NEXT PERIOD)
! 
! [OUTPUT]
! vpr0 AND utilB0
! 
!======================================================
IMPLICIT NONE
!======================================================

! acc1 (wp 1.0-dA) AND acc2 (wp dA)
! scc1 (wp 1.0-dS) AND scc2 (wp dS)

utilB0  = 0.0 ! INITIALIZATION: BEQUEST UTILITY (WHEN NOT SURVIVING)
vpr0    = 0.0 ! INITIALIZATION: VALUE TOMORROW (WHEN SURVIVING) 
	
DO mc = 1,Nm

	prm	= gridmp(mc)  
	apr = apr0 - gridm(jc,hc,mc,icc,pc)
				
    CALL FIND_ACC
        ! INPUT: apr
        ! OUTPUT: acc1 (wp 1.0-dA) AND acc2 (wp dA)
 
    DO hcc = 1,Nh

        temp = one_dA * (1.0-dS) * vfun3(jc+1,acc1,hcc,scc1)   + dA * (1.0-dS) * vfun3(jc+1,acc2,hcc,scc1)     &
             + one_dA *      dS  * vfun3(jc+1,acc1,hcc,scc2)   + dA *      dS  * vfun3(jc+1,acc2,hcc,scc2)   
    
        vpr0 = vpr0 + prm * Ph(jc,hc,hcc) * temp
    
    ENDDO ! hcc    
    
    utilB0 = utilB0 + prm * (one_dA * utilB(acc1) + dA * utilB(acc2))

ENDDO ! mc


ENDSUBROUTINE VINT_2BA_R


!=========================================================
SUBROUTINE VINT_2BB_R
!=========================================================
! [AGE GROUP 2]
! AGE jc = J2-1 (ONE YEAR BEFORE FULL RETIREMENT)
! NOT CLAIMED BENEFIT BEFORE (GROUP B TODAY)
! NOT CLAIM BENEFIT TODAY (THERE IS REFORM UNCERTAINTY) (GROUP B TOMORROW)
!=========================================================
!
! [INPUT]
! CHOICE: apr0
! STATES: jc,hc
!         icc (TODAY'S INSURANCE COVERAGE: BASED ON lc CHOICE) 
!         pc (TODAY'S PARTICIPATION CHOICE)
!         scc1,scc2,dS (NEXT PERIOD)
! 
! [OUTPUT]
! vpr0 AND utilB0 
! 
!======================================================
IMPLICIT NONE
!======================================================

! acc1 (wp 1.0-dA) AND acc2 (wp dA)
! scc1 (wp 1.0-dS) AND scc2 (wp dS)

utilB0  = 0.0 ! INITIALIZATION: BEQUEST UTILITY (WHEN NOT SURVIVING)
vpr0    = 0.0 ! INITIALIZATION: VALUE TOMORROW (WHEN SURVIVING) 
	
DO mc = 1,Nm

	prm	= gridmp(mc)  
	apr = apr0 - gridm(jc,hc,mc,icc,pc)
				
    CALL FIND_ACC
        ! INPUT: apr
        ! OUTPUT: acc1 (wp one_dA=1.0-dA) AND acc2 (wp dA)
 
    DO hcc = 1,Nh

        temp =  ( one_dA * (1.0-dS) * vfun3(jc+1,acc1,hcc,scc1)   + dA * (1.0-dS) * vfun3(jc+1,acc2,hcc,scc1)     &
                + one_dA *      dS  * vfun3(jc+1,acc1,hcc,scc2)   + dA *      dS  * vfun3(jc+1,acc2,hcc,scc2)   ) 
    
        vpr0 = vpr0 + prm * Ph(jc,hc,hcc) * temp
    
    ENDDO ! hcc
    
    utilB0 = utilB0 + prm * (one_dA * utilB(acc1) + dA * utilB(acc2))

ENDDO ! mc


ENDSUBROUTINE VINT_2BB_R



!=============================================================
SUBROUTINE VINT_2BA
!=============================================================
! [AGE GROUP 2]
! NOT CLAIMED BEFORE (GROUP B TODAY)
! CLAIM TODAY (GROUP A TOMORROW)
! THERE IS *NO* REFORM UNCERTAINTY
!=============================================================
!
! [INPUT]
! CHOICE: apr0
! STATES: jc,hc
!         icc (TODAY'S INSURANCE COVERAGE & TOMORROW'S INSURANCE STATE: BASED ON lc CHOICE)  
!         pc (TODAY'S PARTICIPATION CHOICE)
!         scc1,scc2,dS (NEXT PERIOD)
! 
! [OUTPUT]
! vpr0 AND utilB0 
!
!=============================================================
IMPLICIT NONE
!=============================================================
REAL(prec),DIMENSION(Ne):: vpr0_E
REAL(prec),DIMENSION(Ne):: utilB0_E
!=============================================================

vpr0_E   = 0.0
utilB0_E = 0.0

DO mc = 1,Nm    

    prm	= gridmp(mc)  
    apr = apr0 - gridm(jc,hc,mc,icc,pc)
    				
    CALL FIND_ACC
        ! INPUT: apr
        ! OUTPUT: acc1 (wp one_dA=1.0-dA) AND acc2 (wp dA)
    
    DO ecc = 1,Ne
     
        DO hcc = 1,Nh

            temp = one_dA * (1.0-dS) * vfun2A(jc+1,acc1,ecc,hcc,ic,scc1)   + dA * (1.0-dS) * vfun2A(jc+1,acc2,ecc,hcc,ic,scc1)     &
                 + one_dA *      dS  * vfun2A(jc+1,acc1,ecc,hcc,ic,scc2)   + dA *      dS  * vfun2A(jc+1,acc2,ecc,hcc,ic,scc2)  
         
            vpr0_E(ecc) = vpr0_E(ecc) + prm * Ph(jc,hc,hcc) * temp
        
        ENDDO ! hcc
        
        utilB0_E(ecc) = utilB0_E(ecc) + prm * (one_dA * utilB(acc1) + dA * utilB(acc2))
        
    ENDDO ! ecc

ENDDO ! mc


vpr0   = 0.0
utilB0 = 0.0
DO ecc = 1,Ne
	vpr0   = vpr0   + Peta(ec,ecc) * vpr0_E(ecc)
	utilB0 = utilB0 + Peta(ec,ecc) * utilB0_E(ecc)
ENDDO


ENDSUBROUTINE VINT_2BA



!=============================================================
SUBROUTINE VINT_2BB
!=============================================================
! [AGE GROUP 2]
! NOT CLAIMED BEFORE (GROUP B TODAY)
! NOT CLAIM TODAY (GROUP B TOMORROW)
! THERE IS REFORM UNCERTAINTY
!=============================================================
!
! [INPUT]
! CHOICE: apr0
! STATES: jc,hc
!         icc (TODAY'S INSURANCE COVERAGE & TOMORROW'S INSURANCE STATE: BASED ON lc CHOICE)  
!         pc (TODAY'S PARTICIPATION CHOICE)
!         scc1,scc2,dS (NEXT PERIOD)
! 
! [OUTPUT]
! vpr0 AND utilB0 
!
!=============================================================
IMPLICIT NONE
!=============================================================
REAL(prec),DIMENSION(Ne):: vpr0_E
REAL(prec),DIMENSION(Ne):: utilB0_E
!=============================================================

vpr0_E   = 0.0
utilB0_E = 0.0

DO mc = 1,Nm    

    prm	= gridmp(mc)  
    apr = apr0 - gridm(jc,hc,mc,icc,pc)
    				
    CALL FIND_ACC
        ! INPUT: apr
        ! OUTPUT: acc1 (wp one_dA=1.0-dA) AND acc2 (wp dA)
    
    DO ecc = 1,Ne
     
        DO hcc = 1,Nh

            temp = ( one_dA * (1.0-dS) * vfun2B(jc+1,acc1,ecc,hcc,ic,scc1)   + dA * (1.0-dS) * vfun2B(jc+1,acc2,ecc,hcc,ic,scc1)     &
                   + one_dA *      dS  * vfun2B(jc+1,acc1,ecc,hcc,ic,scc2)   + dA *      dS  * vfun2B(jc+1,acc2,ecc,hcc,ic,scc2)   ) 
                    
            vpr0_E(ecc) = vpr0_E(ecc) + prm * Ph(jc,hc,hcc) * temp
        
        ENDDO ! hcc

        utilB0_E(ecc) = utilB0_E(ecc) + prm * (one_dA * utilB(acc1) + dA * utilB(acc2))

    ENDDO ! ecc

ENDDO ! mc


vpr0   = 0.0
utilB0 = 0.0
DO ecc = 1,Ne
	vpr0   = vpr0   + Peta(ec,ecc) * vpr0_E(ecc)
	utilB0 = utilB0 + Peta(ec,ecc) * utilB0_E(ecc)
ENDDO


ENDSUBROUTINE VINT_2BB


!======================================================
SUBROUTINE VINT_1R
!======================================================
! [AGE GROUP 1]
! INTERPOLATE VALUE FUNCTION GIVEN THE CHOICE OF CONSUMPTION
! AND THE NEW ssbal (GIVEN THE LABOR CHOICE TODAY)
!
! AGE J1-1: A YEAR BEFORE SS ELIGIBILITY AGE 
! CLAIM STATUS NEXT PERIOD : GROUP B (NOT CLAIMED)
!======================================================
!
! [INPUT]
! apr0
! CHOICE: cc
! STATES: jc,ec,hc
!         icc (TODAY'S INSURANCE COVERAGE & TOMORROW'S INSURANCE STATE: BASED ON lc CHOICE)
!         pc (TODAY'S PARTICIPATION CHOICE)
!         scc1 (wp 1.0-dS),scc2 (wp dS)
! 
! [OUTPUT]
! vpr0 AND utilB0 
! 
!======================================================
IMPLICIT NONE
!======================================================
REAL(prec),DIMENSION(Ne):: vpr0_E
REAL(prec),DIMENSION(Ne):: utilB0_E
!======================================================

! INITIALIZATION
vpr0_E   = 0.0 
utilB0_E = 0.0 

DO mc = 1,Nm 

    prm	= gridmp(mc)  
    apr = apr0 - gridm(jc,hc,mc,icc,pc)
    				
    CALL FIND_ACC
        ! INPUT: apr
        ! OUTPUT: acc1 (wp 1.0-dA) AND acc2 (wp dA)

    DO ecc = 1,Ne
     
        DO hcc = 1,Nh

            temp = ( one_dA * one_dS * vfun2B(jc+1,acc1,ecc,hcc,ic,scc1)  + dA * one_dS * vfun2B(jc+1,acc2,ecc,hcc,ic,scc1)     &
                   + one_dA *     dS * vfun2B(jc+1,acc1,ecc,hcc,ic,scc2)  + dA *     dS * vfun2B(jc+1,acc2,ecc,hcc,ic,scc2)   ) 

            vpr0_E(ecc) = vpr0_E(ecc) + prm * Ph(jc,hc,hcc) * temp
        
        ENDDO ! hcc
        
        utilB0_E(ecc) = utilB0_E(ecc) + prm * (one_dA * utilB(acc1) + dA * utilB(acc2))

    ENDDO ! ecc

ENDDO ! mc

! INITIALIZATION
vpr0   = 0.0 
utilB0 = 0.0 
DO ecc = 1,Ne
	vpr0   = vpr0   + Peta(ec,ecc) * vpr0_E(ecc)
	utilB0 = utilB0 + Peta(ec,ecc) * utilB0_E(ecc)
ENDDO


ENDSUBROUTINE VINT_1R



!======================================================
SUBROUTINE VINT_1
!======================================================
! [AGE GROUP 1]
! INTERPOLATE VALUE FUNCTION GIVEN THE CHOICE OF CONSUMPTION
! AND THE NEW SSBAL (GIVEN THE LABOR CHOICE TODAY)
!
! STILL AT WORK NEXT PERIOD
!======================================================
!
! [INPUT]
! apr0
! CHOICE: cc
! STATES: jc,ec,hc
!         icc (TODAY'S INSURANCE COVERAGE & TOMORROW'S INSURANCE STATE: BASED ON lc CHOICE)  
!         pc (TODAY'S PARTICIPATION CHOICE)
!         scc1 (wp 1.0-dS),scc2 (wp dS)
! 
! [OUTPUT]
! vpr0 AND utilB0 
! 
!======================================================
IMPLICIT NONE
!======================================================
REAL(prec),DIMENSION(Ne):: vpr0_E
REAL(prec),DIMENSION(Ne):: utilB0_E
!======================================================

! INITIALIZATION
vpr0_E      = 0.0
utilB0_E    = 0.0

DO mc = 1,Nm

    prm	= gridmp(mc)  
	apr = apr0 - gridm(jc,hc,mc,icc,pc)
    				
    CALL FIND_ACC
        ! INPUT: apr
        ! OUTPUT: acc1 (wp 1.0-dA) AND acc2 (wp dA)
            
    DO ecc = 1, Ne
     
        DO hcc = 1,Nh

            temp = ( one_dA * one_dS * vfun1(jc+1,acc1,ecc,hcc,ic,scc1)   + dA * one_dS * vfun1(jc+1,acc2,ecc,hcc,ic,scc1)     &
                   + one_dA *     dS * vfun1(jc+1,acc1,ecc,hcc,ic,scc2)   + dA *     dS * vfun1(jc+1,acc2,ecc,hcc,ic,scc2)   ) 
        
            vpr0_E(ecc) = vpr0_E(ecc) + prm * Ph(jc,hc,hcc) * temp
        
        ENDDO ! hcc

        utilB0_E(ecc) = utilB0_E(ecc) + prm * (one_dA * utilB(acc1) + dA * utilB(acc2))
        
    ENDDO ! ecc

ENDDO ! mc


! INITIALIZATION
vpr0   = 0.0
utilB0 = 0.0
DO ecc = 1,Ne
	vpr0   = vpr0   + Peta(ec,ecc) * vpr0_E(ecc)
	utilB0 = utilB0 + Peta(ec,ecc) * utilB0_E(ecc)
ENDDO


ENDSUBROUTINE VINT_1




ENDMODULE SEARCH_VINT