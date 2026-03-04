MODULE SEARCH_L

USE PARAMS
USE GLOBALS
USE FUNCTIONS
USE NUMERICAL_LIBRARIES   

USE SEARCH_C

IMPLICIT NONE

CONTAINS

! NUMBERS ARE BASED ON AGE GROUPS
! [AGE GROUP 2] CAN WORK & CAN CLAIM SS BENEFIT
! [AGE GROUP 1] WORK

! (LSEARCH) FIND OPTIMAL L
!	-- LSEARCH_2A       [ALREADY CLAIMED IN THE PAST]
!	-- LSEARCH_2BA      [NOT CLAIMED IN THE PAST: CLAIM TODAY]
!	-- LSEARCH_2BB      [NOT CLAIMED IN THE PAST: NOT CLAIM TODAY]
!	-- LSEARCH_1 [NO CLAIM DECISION ALLOWED]


!=========================================================
SUBROUTINE LSEARCH_2A
!=========================================================
! FIND OPTIMAL WORK HOURS 
!=========================================================
!
! [INPUT]
! wage0	= w * e * eff
! x0    = grida_tr(ac) = a + tr 
! ss    = ss_vec(sc)
!
! [OUTPUT]
! SOLUTION: OPTIMAL CONSUMPTION, LABOR AND VALUE FUNCTION
! vfun2A(jc,ac,ec,hc,ic,sc) 
! cfun2A_G(jc,ac,ec,hc,ic,sc) 
! lfun2A_G(jc,ac,ec,hc,ic,sc) 
!
! 
!=========================================================
IMPLICIT NONE
!=========================================================
REAL(prec):: vmaxL
INTEGER:: lmax_G,cmax_G
!=========================================================

vmaxL	= -1.0E+15
lmax_G  = -1
cmax_G  = -1

! FOR lc=1, EXPENDITURES=gridm(jc,hc,mc,2,1) : icc=2 AND pc=2
icc = 2 
pc  = 2
            
DO lc = 1,Nl ! CHECK ALL POINTS

	winc = wage0 * gridl(lc) 
	
	! scc = sc UNLESS SUBJECT TO EARNINGS TEST
	scc1 = sc
    scc2 = sc 
    dS   = 0.0
    
	! EARNING TEST
	ETpen = 0.0 ! INITIALIZAITION
	IF (jc.lt.NRA) THEN 
	    IF ((winc.gt.ETmax).and.(ss.gt.0.0)) THEN
	        ETpen =  MIN(ss,(winc - ETmax) * tauET) 
	        ss_pr = ss *( 1.0 + ssadj(jc+1) * (ETpen/ss)*(ssadj(jc+1)/ssadj(jc)-1.0) )     
	         
    	    IF (ss_pr.gt.ss_max) THEN 
    	        ss_pr = ss_max ! CANNOT EXCEED THE MAX BENEFIT (THIS WON'T HAPPEN WITH POSITIVE PROB)
    	    ENDIF
    	    
	        ssbal_REV = ss_pr 
    	    
	        CALL FIND_SCC_REV
	            ! INPUT: ssbal_REV (BENEFIT TOMORROW)
	            ! OUTPUT: scc1 (wp 1.0-dS) AND scc2 (wp dS)	
	            
	    ENDIF
    ENDIF

	sswinc = MIN(winc,ssbase)
	sstax  = tauSS * sswinc
	
	CALL CSEARCH_2A
	! RETURNS vtempC and ctemp_G

    IF (vtempC>vmaxL) THEN
		vmaxL	= vtempC
		cmax_G  = ctemp_G
		lmax_G  = lc
	ENDIF
	
	icc = ic    ! MUST SET icc=2 ONLY FOR lc=1
	pc  = 1     ! MUST SET pc=2  ONLY FOR lc=1

ENDDO ! lc


! OUTPUT OF THIS ROUTINE: LSEARCH_2A
vfun2A(jc,ac,ec,hc,ic,sc)    = vmaxL
cfun2A_G(jc,ac,ec,hc,ic,sc)  = cmax_G
lfun2A_G(jc,ac,ec,hc,ic,sc)  = lmax_G

ENDSUBROUTINE LSEARCH_2A




!=========================================================
SUBROUTINE LSEARCH_2BA
!=========================================================
! FIND OPTIMAL WORK HOURS
! BENEFIT NOT CLAIMED BEFORE (GROUP B TODAY)
! BUT CLAIM TODAY AND RECEIVE BENEFIT TODAY (GROUP A TOMORROW)
!=========================================================
!
! [INPUT]
! wage0	= w * e * eff
! x0    = grida_tr(ac) = a + tr (IF ELIGIBLE) 
! ss    = ssadj(jc) * ss_vec(sc)
!
! [OUTPUT]
! cmax_G_BA 
! lmax_G_BA 
! vmax_BA
! 
!=========================================================
IMPLICIT NONE
!=========================================================
REAL(prec):: vmaxL
INTEGER:: lmax_G,cmax_G
!=========================================================

vmaxL   = -1.0E+15
lmax_G  = -1
cmax_G  = -1
            
! FOR lc=1, EXPENDITURES=gridm(jc,hc,mc,2,2) : icc=2 (NO GROUP INSURANCE COVERAGE) AND pc=2
icc = 2 
pc  = 2

DO lc = 1,Nl
    
	winc = wage0 * gridl(lc) 
	
	! scc1x/scc2x UNLESS SUBJECT TO EARNINGS TEST (SET AT SEARCH_B.f90)
	scc1 = scc1x
    scc2 = scc2x 
    dS   = 0.0

	! EARNING TEST
	ETpen = 0.0
	IF (jc.lt.NRA) THEN 
	    IF ((winc.gt.ETmax).and.(ss.gt.0.0)) THEN ! EARNINGS TAX > 0
	        ETpen =  MIN(ss,(winc - ETmax) * tauET) 	         
	        ss_pr = ss *( 1.0 + ssadj(jc+1) * (ETpen/ss)*(ssadj(jc+1)/ssadj(jc)-1.0) )    
	         
    	    IF (ss_pr.gt.ss_max) THEN 
    	        ss_pr = ss_max ! CANNOT EXCEED THE MAX BENEFIT (THIS WON'T HAPPEN WITH POSITIVE PROB)
    	    ENDIF
    	    
	        ssbal_REV = ss_pr 
    	    
	        CALL FIND_SCC_REV
	            ! INPUT: ssbal_REV (BENEFIT TOMORROW)
	            ! OUTPUT: scc1 (wp 1.0-dS) AND scc2 (wp dS)	    
	    ENDIF
    ENDIF

	sswinc = MIN(winc,ssbase)
	sstax  = tauSS * sswinc
	
	CALL CSEARCH_2BA
	! RETURNS : 
	! vtempC AND ctemp_G
	
	
    IF (vtempC>vmaxL) THEN
		vmaxL  = vtempC
		lmax_G = lc
		cmax_G = ctemp_G
	ENDIF

	!  MUST SET icc=2 AND pc=2 ONLY FOR lc=1
	icc = ic    
	pc  = 1
        

ENDDO ! lc

! OUTPUT OF THIS ROUTINE: OPTIMAL CONSUMPTION, LABOR AND VALUE FUNCTION

vmax_BA	   = vmaxL
lmax_G_BA  = lmax_G
cmax_G_BA  = cmax_G


ENDSUBROUTINE LSEARCH_2BA



!=========================================================
SUBROUTINE LSEARCH_2BB
!=========================================================
! FIND OPTIMAL WORK HOURS
! BENEFIT NOT CLAIMED BEFORE (GROUP B TODAY)
! AND NOT CLAIM TODAY (GROUP B TOMORROW)
!=========================================================
!
! [INPUT]
! wage0	= w * e * eff
! x0    = grida_tr(ac) = a + tr (IF ELIGIBLE) 
!
! [OUTPUT]
!    vmax_BB : VALUE OF **NOT** CLAIMING TODAY
!    cmax_G_BB
!    lmax_G_BB
! 
!=========================================================
IMPLICIT NONE
!=========================================================
REAL(prec):: vmaxL
INTEGER:: lmax_G,cmax_G
!=========================================================

vmaxL	= -1.0E+15
lmax_G  = -1
cmax_G  = -1


! FOR lc=1, EXPENDITURES=gridm(jc,hc,mc,2,2) : icc=2 AND pc=2    
icc = 2 
pc  = 2

DO lc = 1,Nl

	winc  = wage0 * gridl(lc) 

	sswinc= MIN(winc,ssbase)
	sstax = tauSS * sswinc
 
	ssbal = (grids(sc)*REAL(jc-1)+sswinc)/REAL(jc)
	
	IF (ssbal.gt.ssbase) THEN
	    ssbal = ssbase
	ENDIF
	
	
	
	IF (jc.eq.J2-1) THEN 
	
	    ! RECEIVE BENEFIT AT AGE J2 FOR THE FIRST TIME
	    ! FIND BENEFIT ss_pr RECEIVED TOMORROW
	    ! ssbal BOUNDED BY ssbase (=KINK3) (NO NEED TO CHECK ABOVE KINK3)
	    IF (ssbal.le.KINK1) THEN 
	        ss_pr = ssbal * THETA1
	    ELSEIF (ssbal.le.KINK2) THEN 
	        ss_pr = ss_K1 + (ssbal - KINK1) * THETA2
	    ELSE
	        ss_pr = ss_K2 + (ssbal - KINK2) * THETA3
	    ENDIF	        
	    ss_pr = ss_pr * ssadj(J2)
	    
	    ssbal_REV = ss_pr 
	    
	    CALL FIND_SCC_REV
	        ! INPUT: ssbal_REV (BENEFIT TOMORROW)
	        ! OUTPUT: scc1 (wp 1.0-dS) AND scc2 (wp dS)
	    
	ELSE    
    
    	CALL FIND_SCC    	
	
	ENDIF  
	
	CALL CSEARCH_2BB
	! RETURNS: vtempC AND ctemp_G

    IF (vtempC>vmaxL) THEN
		vmaxL	= vtempC
		cmax_G  = ctemp_G
		lmax_G  = lc
	ENDIF

	! MUST SET icc=2 AND pc=2 ONLY FOR lc=1
	icc = ic    
	pc  = 1
	
ENDDO ! lc


! OUTPUT OF THIS ROUTINE: LSEARCH_2BB
vmax_BB     = vmaxL
cmax_G_BB   = cmax_G
lmax_G_BB   = lmax_G
 

ENDSUBROUTINE LSEARCH_2BB



!=========================================================
SUBROUTINE LSEARCH_1
!=========================================================
! FIND OPTIMAL WORK HOURS GIVEN CONSUMPTION CHOICE cc
!=========================================================
!
! [INPUT]
! cc: CONSUMPTION CHOICE
! wage0	= w * e * eff
! x0    = grida_tr(ac) = a + tr (IF ELIGIBLE) 
!
! [OUTPUT] 
! SOLUTION: OPTIMAL CONSUMPTION, LABOR AND VALUE FUNCTION
! vfun1(jc,ac,ec,hc,ic,sc) 
! cfun1_G(jc,ac,ec,hc,ic,sc) 
! lfun1_G(jc,ac,ec,hc,ic,sc) 
!
! 
!=========================================================
IMPLICIT NONE
!=========================================================
REAL(prec):: vmaxL
INTEGER:: cmax_G,lmax_G
!=========================================================

vmaxL	= -1.0E+15
lmax_G  = -1
cmax_G  = -1


! FOR lc=1, EXPENDITURES = gridm(jc,hc,mc,2,2) : icc = 2 AND pc=2
icc = 2 
pc  = 2

DO lc = 1,Nl 
    
	winc = wage0 * gridl(lc) 

	sswinc= MIN(winc,ssbase)
	sstax = tauSS * sswinc
	
	z0 = winc + beq - sstax - tauMed*winc 

	ssbal = (grids(sc)*REAL(jc-1)+sswinc)/REAL(jc)
    
    IF (ssbal.gt.ssbase) THEN
	    ssbal   = ssbase
	ENDIF
	
   	CALL FIND_SCC
	! INPUT : ssbal
	! OUTPUT: scc1 wp one_dS AND scc2 wp dS 
	
!	utilL0 = griduL(lc,hc) 
	CALL CSEARCH_1
	! RETURNS: ctemp_G AND vtempC	

    IF (vtempC>vmaxL) THEN
		vmaxL  = vtempC
		cmax_G = ctemp_G
		lmax_G = lc
	ENDIF
	
	! MUST SET icc=2 AND pc=2 ONLY FOR lc=1 
	icc = ic 
	pc  = 1	

ENDDO ! lc


! OUTPUT OF THIS ROUTINE: LSEARCH_1
vfun1(jc,ac,ec,hc,ic,sc)	= vmaxL
cfun1_G(jc,ac,ec,hc,ic,sc)  = cmax_G
lfun1_G(jc,ac,ec,hc,ic,sc)  = lmax_G

ENDSUBROUTINE LSEARCH_1



ENDMODULE SEARCH_L