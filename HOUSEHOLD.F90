SUBROUTINE HOUSEHOLD
 
!=========================================================================
! THIS SUBROUTINE SOLVES THE HOUSEHOLD PROBLEM
!=========================================================================
! OUTPUT
! CONSUMPTION DECISION  cfun3_G,cfun2A_G,cfun2B_G,cfun1_G 
! LABOR DECISION	    lfun2A_G,lfun2B_G,lfun1_G
! BENEFIT DECISION      bfun2B_G
! VALUE FUNCTION	    vfun3,vfun2A,vfun2B,vfun1
!=========================================================================


USE PARAMS
USE GLOBALS
USE FUNCTIONS
USE NUMERICAL_LIBRARIES   

USE SEARCH_C
USE SEARCH_B
USE SEARCH_L
USE SEARCH_VINT

IMPLICIT NONE

INTEGER,PARAMETER:: cmin_n = 1 !Na ! Nc

!===============
! AGE GROUPS
!===============
! GROUP 3 -- J2 TO Nj
! GROUP 2 -- J1 TO J2-1 
! GROUP 1 -- 1 to J1-1
! Nj: MAXIMUM AGE (AGE 90)
! J1: EARLY RETIREMENT AGE (AGE 62)
! J2: FULL RETIREMENT AGE (NO MORE WORK) (AGE 70)


! INITIALIZE VALUE FUNCTION AND DECISION RULES
vfun3	= -1.e+10
vfun2A	= -1.e+10
vfun2B	= -1.e+10
vfun1	= -1.e+10

cfun3_G	    = -1
cfun2A_G	= -1
cfun2B_G	= -1
cfun1_G	    = -1

lfun2A_G	= -1
lfun2B_G	= -1
lfun1_G	    = -1

bfun2B_G    = -1


! START FROM AGE NJ AND GO BACKWARDS TO AGE 1

!================================================
! [AGE GROUP 3X] 
!================================================
! LAST AGE Nj
!================================================

jc = Nj 

300 FORMAT ("+",a,i5)
WRITE(0,300) '  AGE = ',jc
    
DO ac = 1,Na

    x0 = grida_tr(ac)
    
    DO hc = 1,Nh
    beta_sv_B = gbeta * (1.0 - sv(jc,hc)) ! EFFECTIVE DISCOUNT FACTOR IN CASE OF DEATH (AND LEAVING BEQUEST)

    DO sc = 1,Ns

	    ! FIND EFFICIENT STARTING POINT IN SEARCH_C
	    IF (ac.le.cmin_n) THEN 
            cc_min = 1
	    ELSE
	        cc_min = cfun3_G(jc,ac-cmin_n,hc,sc)
        ENDIF
        
	    ss = ss_vec(sc)	
    	
        CALL CSEARCH_3X 
        ! RETURNS: 
        ! vfun3(Nj,ac,hc,sc) & cfun3_G(Nj,ac,hc,sc)
    
    ENDDO ! sc
    ENDDO ! hc
    
ENDDO ! ac



!====================================================
! [AGE GROUP 3] 
!====================================================
! REMAINING RETIRED: FROM AGE J2 TO Nj-1
!====================================================

DO jc = Nj-1,J2,-1

    WRITE(0,300) '  AGE = ',jc 

DO ac = 1,Na

    x0 = grida_tr(ac)

DO hc = 1,Nh

    beta_sv   = gbeta * sv(jc,hc) 
    beta_sv_B = gbeta * (1.0 - sv(jc,hc))

DO sc = 1,Ns

	ss = ss_vec(sc)
	
	! FIND EFFICIENT STARTING POINT IN SEARCH_C
	IF (ac.le.cmin_n) THEN 
        cc_min = 1
	ELSE
	    cc_min = cfun3_G(jc,ac-cmin_n,hc,sc)
    ENDIF
    
	CALL CSEARCH_3 
	! RETURNS: 
	! vfun3(jc,ac,hc,sc) 
	! cfun3_G(jc,ac,hc,sc) 
	
ENDDO ! sc
ENDDO ! hc
ENDDO ! ac
ENDDO ! jc



!==================================================================
! [AGE GROUP 2] 
!==================================================================
! GROUP 2A: ALREADY CLAIMED BENEFIT
! GROUP 2B: NOT YET CLAIMED AND DECIDE WHETHER TO CLAIM BENEFIT 
!==================================================================

DO jc = J2-1,J1,-1  

    WRITE(0,300) '  AGE = ',jc
    
    eff	= grideff(jc)

DO ac = 1,Na
    x0 	= grida_tr(ac)

DO ec = 1,Ne
    e	    = gride(ec)
    wage0	= w * e * eff

DO hc = 1,Nh    
    beta_sv   = gbeta * sv(jc,hc)
    beta_sv_B = gbeta * (1.0 - sv(jc,hc))

DO ic = 1,Ni

DO sc = 1,Ns


    !==========
    ! GROUP A 
    !==========
    ! SS ALREADY CLAIMED 
    
    ss = ss_vec(sc)
        	    
        	    
	! FIND EFFICIENT STARTING POINT IN SEARCH_C
	IF (ac.le.cmin_n) THEN 
        cc_min = 1
	ELSE
	    cc_min = cfun2A_G(jc,ac-cmin_n,ec,hc,ic,sc) 
    ENDIF
    
    CALL LSEARCH_2A
	    ! RETURNS	vfun2A(jc,ac,ec,hc,ic,sc)
	    !			cfun2A_G(jc,ac,ec,hc,ic,sc)
	    !			lfun2A_G(jc,ac,ec,hc,ic,sc)


    !==========
    ! GROUP B
    !==========	
    ! SS NOT YET CLAIMED
    	    	           	    	
    ! FIND EFFICIENT STARTING POINT IN SEARCH_C
	IF (ac.le.cmin_n) THEN 
        cc_min = 1
	ELSE
	    cc_min = cfun2B_G(jc,ac-cmin_n,ec,hc,ic,sc) 
    ENDIF
    
	CALL BSEARCH 
	    ! CALL LSEARCH_2BA/CSEARCH_2BA ! IF CLAIMING TODAY 
	    ! CALL LSEARCH_2BB/CSEARCH_2BB ! IF NOT CLAIMING TODAY 
	    
	    ! RETURNS	vfun2B(jc,ac,ec,hc,ic,sc)
	    !			cfun2B_G(jc,ac,ec,hc,ic,sc)
	    !			lfun2B_G(jc,ac,ec,hc,ic,sc) 
	    !			bfun2B_G(jc,ac,ec,hc,ic,sc) (=1 CLAIM SS BENEFIT TODAY, =2 NOT CLAIM TODAY)   


ENDDO ! sc
ENDDO ! ic
ENDDO ! hc
ENDDO ! ec
ENDDO ! ac
ENDDO ! jc



!=============================================
! [AGE GROUP 1] 
!=============================================
! WORKERS
!=============================================

DO jc = J1-1,1,-1

WRITE(0,300) '  AGE = ',jc

DO ac = 1,Na

x0 = grida_tr(ac)

DO ec = 1,Ne

e	    = gride(ec)
eff	    = grideff(jc)
wage0	= w * e * eff 

DO hc = 1,Nh

beta_sv   = gbeta * sv(jc,hc)
beta_sv_B = gbeta * (1.0 - sv(jc,hc))

DO ic = 1,Ni

DO sc = 1,Ns

    ! FIND EFFICIENT STARTING POINT IN SEARCH_C
	IF (ac.le.cmin_n) THEN 
        cc_min = 1
	ELSE
	    cc_min = cfun1_G(jc,ac-cmin_n,ec,hc,ic,sc) 
    ENDIF
    

	CALL LSEARCH_1
	! RETURNS	vfun1(jc,ac,ec,hc,ic,sc)
	!			cfun1_G(jc,ac,ec,hc,ic,sc)
	!			lfun1_G(jc,ac,ec,hc,ic,sc) 

ENDDO ! sc
ENDDO ! ic
ENDDO ! hc
ENDDO ! ec
ENDDO ! ac
ENDDO ! jc
    

ENDSUBROUTINE HOUSEHOLD
 