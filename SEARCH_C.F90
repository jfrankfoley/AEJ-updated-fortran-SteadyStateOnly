MODULE SEARCH_C

USE PARAMS
USE GLOBALS
USE FUNCTIONS
USE NUMERICAL_LIBRARIES   

USE SEARCH_VINT

IMPLICIT NONE

CONTAINS

! NUMBERS ARE BASED ON AGE GROUPS
! [AGE GROUP 3] RETIRED & NO WORK
! [AGE GROUP 2] CAN WORK & CAN CLAIM SS BENEFIT (IF NOT CLAIMED BEFORE)
! [AGE GROUP 1] WORK


! (CSEARCH) FIND OPTIMAL CONSUMPTION GRID
!   -- CSEARCH_3X    (AGE Nj)
!	-- CSEARCH_3
!   -- CSEARCH_2A    (ALREADY CLAIMED BENEFIT)
!   -- CSEARCH_2BB   (NOT CLAIMED BEFORE. NOT CLAIM TODAY) 
!   -- CSEARCH_2BA   (NOT CLAIMED BEFORE. CLAIM TODAY)
!   -- CSEARCH_1 


!=========================================================
SUBROUTINE CSEARCH_3X
!=========================================================
! [AGE GROUP 3X: AGE Nj] 
! FIND OPTIMAL CONSUMPTION
! FULLY RETIRED AGENTS (LAST AGE OF LIFE)
!=========================================================
!
! [INPUT]
! x0 = grida_tr(ac) = a + tr : ASSETS + TRANSFER (IF ELIGIBLE) 
! ss = ss_vec(sc)
!
! [OUTPUT] 
! SOLUTION: OPTIMAL CONSUMPTION AND VALUE FUNCTION
! vfun3(Nj,ac,hc,sc) 
! cfun3_G(Nj,ac,hc,sc) 
! 
!=========================================================
IMPLICIT NONE
!=========================================================
REAL(prec):: vtemp0
REAL(prec):: vmaxC
INTEGER:: cmax_G
!=========================================================

! INITIALIZATION
vmaxC	= -1.0E+15           
cmax_G	= -1

cskipR	= REAL(Nc - cc_min)/REAL(intC)
cskip	= CEILING(cskipR)

!========================
! CSEARCH_3X [BLOCK #1/3] 
!========================

!  EVALUATE 5 COARSE GRID POINTS

DO cc0 = 1,intC+1  
	
	cc   = cc_min + cskipR * (cc0-1)  
	k0   = x0 - gridATC(cc)

	IF (k0<-blim) GO TO 102
		! NEGATIVE SAVING : VIOLATION OF BORROWING CONSTRAINT
		! CAN EXIT THE LOOP OF COARSE GRIDS. MORE CONSUMPTION WILL ONLY REDUCE SAVING.
		! THIS CAN'T HAPPEN AT LEAST AT THE LOWEST GRID gridc(1) AS LONG AS gridc(1) < cbar EVEN WITH ac = 1 
		
	tax0 = TAX_FUN(r*k0) 
		
	utilB0 = 0.0 ! INITIALIZATION: BEQUEST UTILITY 
	
	apr0 = GIR * k0 - tax0 + ss + beq

	DO mc = 1,Nm
	
	    prm = gridmp(mc)
	    apr = apr0 - gridm(jc,hc,mc,1,1)
	    
	    CALL FIND_ACC 
	    ! INPUT: apr
	    ! OUTPUT: acc1 (wp 1.0-dA) AND acc2 (wp dA)
	    
		utilB0 = utilB0 + prm * ((1.0-dA) * utilB(acc1) + dA * utilB(acc2))

	ENDDO ! mc

    vtemp0 = griduC(cc) + beta_sv_B * utilB0

    IF (vtemp0>vmaxC) THEN      
		vmaxC = vtemp0
        cmax_G = cc
	ELSE
		GOTO 102
    ENDIF

ENDDO ! cc0

!  SEARCH OVER REMAINING GRID POINTS

102 continue

IF (cskip<2) GO TO 109

cskip = cskip/2


!=========================
! CSEARCH_3X [BLOCK #2/3] 
!=========================

IF (cmax_G>cc_min) THEN  

	cc = cmax_G - cskip
	
	k0   = x0 - gridATC(cc)

	
	tax0 = TAX_FUN(r*k0) 
	
	utilB0 = 0.0 ! INITIALIZATION: BEQUEST UTILITY 
	
	apr0 = GIR * k0 - tax0 + ss + beq

	DO mc = 1,Nm
	
	    prm = gridmp(mc)
	    apr = apr0 - gridm(jc,hc,mc,1,1)
	    
	    CALL FIND_ACC 
	    ! INPUT: apr
	    ! OUTPUT: acc1 (wp 1.0-dA) AND acc2 (wp dA)
	    
		utilB0 = utilB0 + prm * ((1.0-dA) * utilB(acc1) + dA * utilB(acc2))
		
	ENDDO ! mc

    vtemp0 = griduC(cc) + beta_sv_B * utilB0

	IF (vtemp0>vmaxC) THEN
		vmaxC  = vtemp0
		cmax_G = cc
        GOTO 102
    ENDIF

ENDIF 


!=========================
! CSEARCH_3X [BLOCK #3/3] 
!=========================

IF (cmax_G < Nc) THEN 

	cc = cmax_G + cskip
	
	k0 = x0 - gridATC(cc)

    IF (k0.lt.-blim) GOTO 102

	tax0 = TAX_FUN(r*k0) 
	
	utilB0 = 0.0 ! INITIALIZATION: BEQUEST UTILITY 
	
	apr0 = GIR * k0 - tax0 + ss + beq

	DO mc = 1,Nm
	
	    prm = gridmp(mc)
	    apr = apr0 - gridm(jc,hc,mc,1,1)
	    
	    CALL FIND_ACC 
	    ! INPUT: apr
	    ! OUTPUT: acc1 (wp 1.0-dA) AND acc2 (wp dA)
	    
		utilB0 = utilB0 + prm * ((1.0-dA) * utilB(acc1) + dA * utilB(acc2))
		
	ENDDO ! mc

    vtemp0 = griduC(cc) + beta_sv_B * utilB0
	
    IF (vtemp0>vmaxC) THEN
		vmaxC  = vtemp0
		cmax_G = cc
        !GO TO 102
    ENDIF

ENDIF 

GOTO 102

109 CONTINUE

! OUTPUT OF THIS ROUTINE: CSEARCH_3X
vfun3(jc,ac,hc,sc)     = vmaxC
cfun3_G(jc,ac,hc,sc)   = cmax_G

ENDSUBROUTINE CSEARCH_3X





!=========================================================
SUBROUTINE CSEARCH_3
!=========================================================
! [AGE GROUP 3] 
! FIND OPTIMAL CONSUMPTION  
! FULLY RETIRED AGENTS
!=========================================================
!
! [INPUT]
! x0 = grida_tr(ac) = a + tr : ASSETS + TRANSFER (IF ELIGIBLE) 
! ss = ss_vec(sc)
!
! [OUTPUT] 
! SOLUTION: OPTIMAL CONSUMPTION AND VALUE FUNCTION
! vfun3(jc,ac,hc,sc) 
! cfun3_G(jc,ac,hc,sc) 
! 
!=========================================================
IMPLICIT NONE
!=========================================================
REAL(prec):: vtemp0
REAL(prec):: vmaxC
INTEGER:: cmax_G
!=========================================================

! INITIALIZATION
vmaxC	= -1.0E+15           
cmax_G	= -1

cskipR	= REAL(Nc - cc_min)/REAL(intC)
cskip	= CEILING(cskipR)


!=======================
! CSEARCH_3 [BLOCK #1/3] 
!=======================

!  EVALUATE 5 COARSE GRID POINTS

DO cc0 = 1,intC+1  
	
	cc   = cc_min + cskipR * (cc0-1)  
	
	k0   = x0 - gridATC(cc)

	IF (k0<-blim) GO TO 202
		! NEGATIVE SAVING 
		! CAN EXIT THE LOOP OF COARSE GRIDS. MORE CONSUMPTION WILL ONLY REDUCE SAVING.
		! THIS CAN'T HAPPEN AT LEAST FOR SOME GRID S.T. gridc(cc) < cbar, 
		! EVEN WITH ac = 1 
 
	tax0 = TAX_FUN(r*k0) 
	
	apr0 = GIR * k0 - tax0 + ss + beq
	
	CALL VINT_3
	! RETURNS vpr0 AND utilB0 

    vtemp0 = griduC(cc) + beta_sv * vpr0 + beta_sv_B * utilB0

    IF (vtemp0>vmaxC) THEN      
		vmaxC  = vtemp0
        cmax_G = cc
	ELSE
		GOTO 202
    ENDIF

ENDDO ! cc0


!  SEARCH OVER REMAINING GRID POINTS

202 continue

IF (cskip<2) GO TO 209

cskip = cskip/2


!=======================
! CSEARCH_3 [BLOCK #2/3] 
!=======================

IF (cmax_G>cc_min) THEN  

	cc = cmax_G - cskip
	
	k0   = x0 - gridATC(cc)

		
	tax0 = TAX_FUN(r*k0) 
	
	apr0 = GIR * k0 - tax0 + ss + beq
		
	CALL VINT_3
	! RETURNS vpr0 AND utilB0
	
    vtemp0 = griduC(cc) + beta_sv * vpr0 + beta_sv_B * utilB0

    IF (vtemp0>vmaxC) THEN      
		vmaxC  = vtemp0
        cmax_G = cc
	ELSE
		GOTO 202
    ENDIF

ENDIF


!=======================
! CSEARCH_3 [BLOCK #3/3] 
!=======================

IF (cmax_G < Nc) THEN 

	cc = cmax_G + cskip
	
	k0   = x0 - gridATC(cc)

	IF (k0<-blim) GOTO 202
		
	tax0 = TAX_FUN(r*k0) 
	
	apr0 = GIR * k0 - tax0 + ss + beq

	CALL VINT_3
	! RETURNS vpr0 AND utilB0

    vtemp0 = griduC(cc) + beta_sv * vpr0 + beta_sv_B * utilB0 

    IF (vtemp0>vmaxC) THEN      
		vmaxC  = vtemp0
        cmax_G = cc
		!GOTO 202
    ENDIF

ENDIF
	
GOTO 202

209 CONTINUE

! OUTPUT OF THIS ROUTINE: CSEARCH_3
vfun3(jc,ac,hc,sc)     = vmaxC
cfun3_G(jc,ac,hc,sc)   = cmax_G

ENDSUBROUTINE CSEARCH_3



!============================================================
SUBROUTINE CSEARCH_2A
!============================================================
! [AGE GROUP 2-A]
! ALREADY CLAIMED BENEFITS GIVEN LABOR CHOICE lc
!============================================================
!
! [INPUT]
! x0 = grida_tr(ac)= asset + transfer (IF ELIGIBLE)
! ss = ss_vec(sc)
! winc,sstax,ETpen
! scc1,scc2,dS
!
! [OUTPUT] 
! vtempC AND ctemp_G
!
!=========================================================       
IMPLICIT NONE
!=========================================================
REAL(prec):: vtemp0
!=========================================================


vtempC	= -1.0E+15           
ctemp_G	= -1

cskipR	= REAL(Nc - cc_min)/REAL(intC)
cskip	= CEILING(cskipR)


!==========================
! CSEARCH_2A [BLOCK #1/3] 
!==========================

! EVALUATE 5 COARSE GRID POINTS

DO cc0 = 1,intC+1  
	
	cc = cc_min + cskipR * (cc0-1)  
		
	k0   = x0 - gridATC(cc)

	IF (k0<-blim) GO TO 302
		! NEGATIVE SAVING 
		! CAN EXIT THE LOOP OF COARSE GRIDS. MORE CONSUMPTION WILL ONLY REDUCE SAVING.
		! THIS CAN'T HAPPEN AT LEAST FOR SOME GRID S.T. gridc(cc) < cbar, 
		! EVEN WITH ac = 1 			

    tax0    = TAX_FUN(r*k0+winc) +  tauMed * winc
    
	apr0    = GIR * k0 + winc + ss + beq - ETpen - tax0 - sstax
	
	IF (jc.eq.J2-1) THEN 
		CALL VINT_2A_R ! RETURNS vpr0 AND utilB0 
	ELSE 
		CALL VINT_2A ! RETURNS vpr0 AND utilB0  
	ENDIF

	vtemp0 = griduCL(cc,lc,hc) + beta_sv * vpr0 + beta_sv_B * utilB0

    IF (vtemp0>vtempC) THEN
		vtempC	= vtemp0
		ctemp_G	= cc
	ELSE
		GOTO 302
    ENDIF

ENDDO ! cc0


!  SEARCH OVER REMAINING GRID POINTS

302 CONTINUE

IF (cskip<2) GOTO 309

cskip = cskip/2


!==========================
! CSEARCH_2A [BLOCK #2/3] 
!==========================

IF (ctemp_G>cc_min) THEN 

	cc = ctemp_G - cskip
	
	k0   = x0 - gridATC(cc)
	

    tax0    = TAX_FUN(r*k0+winc) +  tauMed * winc
    
	apr0    = GIR * k0 + winc + ss + beq - ETpen - tax0 - sstax
	
	IF (jc.eq.J2-1) THEN 
		CALL VINT_2A_R ! RETURNS vpr0 AND utilB0 
	ELSE 
		CALL VINT_2A ! RETURNS vpr0 AND utilB0  
	ENDIF

	vtemp0 = griduCL(cc,lc,hc) + beta_sv * vpr0 + beta_sv_B * utilB0

    IF (vtemp0>vtempC) THEN
		vtempC	= vtemp0
		ctemp_G	= cc
		GOTO 302
    ENDIF
    
ENDIF



!==========================
! CSEARCH_2A [BLOCK #3/3] 
!==========================

IF (ctemp_G < Nc) THEN  

	cc = ctemp_G + cskip

	k0   = x0 - gridATC(cc)

	IF (k0<-blim) GOTO 302

    tax0    = TAX_FUN(r*k0+winc) +  tauMed * winc
    
	apr0    = GIR * k0 + winc + ss + beq - ETpen - tax0 - sstax
	
	IF (jc.eq.J2-1) THEN 
		CALL VINT_2A_R ! RETURNS vpr0 AND utilB0 
	ELSE 
		CALL VINT_2A ! RETURNS vpr0 AND utilB0  
	ENDIF

	vtemp0 = griduCL(cc,lc,hc) + beta_sv * vpr0 + beta_sv_B * utilB0

    IF (vtemp0>vtempC) THEN
		vtempC	= vtemp0
		ctemp_G	= cc
		!GOTO 302
    ENDIF


ENDIF

GOTO 302

309 CONTINUE

! OUTPUT OF THIS ROUTINE: CSEARCH_2A
! vtempC AND ctemp_G


ENDSUBROUTINE CSEARCH_2A



!===============================================================
SUBROUTINE CSEARCH_2BA
!===============================================================
! [AGE GROUP 2]
! NOT YET CLAIMED BENEFITS (GROUP B TODAY)
! CLAIM TODAY (GROUP A TOMORROW)
! FIND OPTIMAL CONSUMPTION GIVEN LABOR CHOICE
!===============================================================
!
! [INPUT]
! x0 = grida_tr(ac) = a + tr (IF ELIGIBLE) 
! ss = ssadj(jc) * ss_vec(sc)
! winc,sstax,ETpen
!
! [OUTPUT] 
! vtempC AND ctemp_G
!
!===============================================================       
IMPLICIT NONE
!===============================================================
REAL(prec):: vtemp0
!===============================================================

vtempC	= -1.0E+15           
ctemp_G	= -1

cskipR	= REAL(Nc - cc_min)/REAL(intC)
cskip	= CEILING(cskipR)


!============================
! CSEARCH_2_BA [BLOCK #1/3] 
!============================

! EVALUATE 5 COARSE GRID POINTS

DO cc0 = 1,intC+1  
	
	cc = cc_min + cskipR * (cc0-1)  

	k0   = x0 - gridATC(cc)

	IF (k0<-blim) GO TO 402
		! NEGATIVE SAVING 
		! CAN EXIT THE LOOP OF COARSE GRIDS. MORE CONSUMPTION WILL ONLY REDUCE SAVING.
		! THIS CAN'T HAPPEN AT LEAST FOR SOME GRID S.T. gridc(cc) < cbar, 
		! EVEN WITH ac = 1 		

    tax0    = TAX_FUN(r*k0+winc) +  tauMed * winc
    
	apr0    = GIR * k0 + winc + ss + beq - ETpen - tax0 - sstax
	
	IF (jc.eq.J2-1) THEN 
		CALL VINT_2BA_R ! RETURNS vpr0 AND utilB0 
	ELSE 
		CALL VINT_2BA ! RETURNS vpr0 AND utilB0  
	ENDIF
	
	vtemp0 = griduCL(cc,lc,hc) + beta_sv * vpr0 + beta_sv_B * utilB0

    IF (vtemp0>vtempC) THEN
		vtempC	= vtemp0
		ctemp_G	= cc
	ELSE
		GOTO 402
    ENDIF

ENDDO ! cc0


!  SEARCH OVER REMAINING GRID POINTS

402 CONTINUE

IF (cskip<2) GOTO 409

cskip = cskip/2


!============================
! CSEARCH_2_BA [BLOCK #2/3] 
!============================

IF (ctemp_G>cc_min) THEN 

	cc = ctemp_G - cskip
	
	k0   = x0 - gridATC(cc)
	
    tax0    = TAX_FUN(r*k0+winc) +  tauMed * winc
    
	apr0    = GIR * k0 + winc + ss + beq - ETpen - tax0 - sstax
	
	IF (jc.eq.J2-1) THEN 
		CALL VINT_2BA_R ! RETURNS vpr0 AND utilB0 
	ELSE 
		CALL VINT_2BA ! RETURNS vpr0 AND utilB0  
	ENDIF
	
	vtemp0 = griduCL(cc,lc,hc) + beta_sv * vpr0 + beta_sv_B * utilB0
					
    IF (vtemp0>vtempC) THEN
		vtempC	= vtemp0
		ctemp_G	= cc
		GOTO 402
    ENDIF
    
ENDIF



!============================
! CSEARCH_2_BA [BLOCK #3/3] 
!============================

IF (ctemp_G < Nc) THEN  

	cc = ctemp_G + cskip

	k0   = x0 - gridATC(cc)

	IF (k0<-blim) GOTO 402
	
    tax0    = TAX_FUN(r*k0+winc) +  tauMed * winc
    
	apr0    = GIR * k0 + winc + ss + beq - ETpen - tax0 - sstax
	
	IF (jc.eq.J2-1) THEN 
		CALL VINT_2BA_R ! RETURNS vpr0 AND utilB0 
	ELSE 
		CALL VINT_2BA ! RETURNS vpr0 AND utilB0  
	ENDIF
	
	vtemp0 = griduCL(cc,lc,hc) + beta_sv * vpr0 + beta_sv_B * utilB0
					
    IF (vtemp0>vtempC) THEN
		vtempC	= vtemp0
		ctemp_G	= cc
		!GOTO 402
    ENDIF
    
ENDIF

GOTO 402

409 CONTINUE

! OUTPUT OF THIS ROUTINE: CSEARCH_2BA
! vtempC AND ctemp_G


ENDSUBROUTINE CSEARCH_2BA



!===============================================================
SUBROUTINE CSEARCH_2BB
!===============================================================
! [AGE GROUP 2]
! NOT YET CLAIMED BENEFITS (GROUP B TODAY)
! DO NOT CLAIM TODAY (GROUP B NEXT PERIOD)
! FIND OPTIMAL CONSUMPTION AND LABOR HOURS (VIA LSEARCH_2BB)
!===============================================================
!
! [INPUT]
! x0 = grida_tr(ac) = a + tr (IF ELIGIBLE) 
!
! [OUTPUT] 
! SOLUTION: OPTIMAL CONSUMPTION, LABOR AND VALUE FUNCTION
! vmax_BB
! cmax_G_BB 
! lmax_G_BB 
!
!===============================================================
IMPLICIT NONE
!===============================================================
REAL(prec):: vtemp0
!===============================================================

vtempC	= -1.0E+15           
ctemp_G	= -1

cskipR	= REAL(Nc - cc_min)/REAL(intC)
cskip	= CEILING(cskipR)


!============================
! CSEARCH_2BB [BLOCK #1/3] 
!============================

! EVALUATE 5 COARSE GRID POINTS

DO cc0 = 1,intC+1  
	
	cc = cc_min + cskipR * (cc0-1)  
	
	k0   = x0 - gridATC(cc)

	IF (k0<-blim) GO TO 502
		! NEGATIVE SAVING 
		! CAN EXIT THE LOOP OF COARSE GRIDS. MORE CONSUMPTION WILL ONLY REDUCE SAVING.
		! THIS CAN'T HAPPEN AT LEAST FOR SOME GRID S.T. gridc(cc) < cbar, 
		! EVEN WITH ac = 1 		
		
    tax0    = TAX_FUN(r*k0+winc) +  tauMed * winc
    
    apr0    = GIR * k0 + winc + beq - tax0 - sstax

    IF (jc.eq.J2-1) THEN     
        CALL VINT_2BB_R ! RETURNS vpr0 AND utilB0 
	ELSE
    	CALL VINT_2BB ! RETURNS vpr0 AND utilB0 
    ENDIF
    
	vtemp0 = griduCL(cc,lc,hc) + beta_sv * vpr0 + beta_sv_B * utilB0
					
    IF (vtemp0>vtempC) THEN
		vtempC	= vtemp0
		ctemp_G	= cc
	ELSE
		GOTO 502
    ENDIF

ENDDO ! cc0


!  SEARCH OVER REMAINING GRID POINTS

502 CONTINUE

IF (cskip<2) GOTO 509

cskip = cskip/2


!============================
! CSEARCH_2BB [BLOCK #2/3] 
!============================

IF (ctemp_G>cc_min) THEN 

	cc = ctemp_G - cskip
	
	k0   = x0 - gridATC(cc)

    tax0    = TAX_FUN(r*k0+winc) +  tauMed * winc
    
    apr0    = GIR * k0 + winc + beq - tax0 - sstax

    IF (jc.eq.J2-1) THEN     
        CALL VINT_2BB_R ! RETURNS vpr0 AND utilB0 
	ELSE
    	CALL VINT_2BB ! RETURNS vpr0 AND utilB0 
    ENDIF
    
	vtemp0 = griduCL(cc,lc,hc) + beta_sv * vpr0 + beta_sv_B * utilB0
					
    IF (vtemp0>vtempC) THEN
		vtempC	= vtemp0
		ctemp_G	= cc
		GOTO 502
    ENDIF
	

ENDIF


!============================
! CSEARCH_2BB [BLOCK #3/3] 
!============================

IF (ctemp_G < Nc) THEN  

	cc = ctemp_G + cskip

	k0   = x0 - gridATC(cc)

	IF (k0<-blim) GOTO 502

    tax0    = TAX_FUN(r*k0+winc) +  tauMed * winc
    
    apr0    = GIR * k0 + winc + beq - tax0 - sstax

    IF (jc.eq.J2-1) THEN     
        CALL VINT_2BB_R ! RETURNS vpr0 AND utilB0 
	ELSE
    	CALL VINT_2BB ! RETURNS vpr0 AND utilB0 
    ENDIF
    
	vtemp0 = griduCL(cc,lc,hc) + beta_sv * vpr0 + beta_sv_B * utilB0
					
    IF (vtemp0>vtempC) THEN
		vtempC	= vtemp0
		ctemp_G	= cc
		!GOTO 502
    ENDIF

ENDIF

GOTO 502

509 CONTINUE

! OUTPUT OF THIS ROUTINE: CSEARCH_2BB
! vtempC AND ctemp_G


ENDSUBROUTINE CSEARCH_2BB



!=========================================================
SUBROUTINE CSEARCH_1
!=========================================================
! [AGE GROUP 1] 
! FIND OPTIMAL CONSUMPTION AND LABOR HOURS (VIA LSEARCH_1)
! WORKERS 
!=========================================================
!
! [INPUT]
! x0 = grida_tr(ac) = a + tr (IF ELIGIBLE) 
! z0 =  winc + beq - sstax - tauMed*winc (NOT: winc + beq - wtax - sstax)
! winc,sstax
! scc1,scc2,dS
!
! [OUTPUT] 
! ctemp_G AND vtempC
!
!=========================================================      
IMPLICIT NONE
!=========================================================
REAL(prec):: vtemp0
!========================================================= 

vtempC	= -1.0E+15           
ctemp_G	= -1

cskipR	= REAL(Nc - cc_min)/REAL(intC)
cskip	= CEILING(cskipR)


!=======================
! CSEARCH_1 [BLOCK #1/3] 
!=======================

! EVALUATE 5 COARSE GRID POINTS

DO cc0 = 1,intC+1  
	
	cc = cc_min + cskipR * (cc0-1)  
	
	k0 = x0 - gridATC(cc)

	IF (k0<-blim) GO TO 602
		! NEGATIVE SAVING 
		! CAN EXIT THE LOOP OF COARSE GRIDS. MORE CONSUMPTION WILL ONLY REDUCE SAVING.
		! THIS CAN'T HAPPEN AT LEAST FOR SOME GRID S.T. gridc(cc) < cbar, 
		! EVEN WITH ac = 1 		

    tax0    = TAX_FUN(r*k0+winc) 
    
	apr0    = GIR * k0 + z0 - tax0
	    
	IF (jc.eq.J1-1) THEN 
		CALL VINT_1R ! RETURNS vpr0 AND utilB0
	ELSE 
		CALL VINT_1  ! RETURNS vpr0 AND utilB0
	ENDIF
	
	vtemp0 = griduCL(cc,lc,hc) + beta_sv * vpr0 + beta_sv_B * utilB0
					
    IF (vtemp0>vtempC) THEN
		vtempC	= vtemp0
		ctemp_G	= cc
	ELSE
		GOTO 602
    ENDIF

ENDDO ! cc0
	
!  SEARCH OVER REMAINING GRID POINTS

602 CONTINUE

IF (cskip<2) GOTO 609

cskip = cskip/2


!=======================
! CSEARCH_1 [BLOCK #2/3] 
!=======================

IF (ctemp_G>cc_min) THEN 

	cc = ctemp_G - cskip
	
	k0   = x0 - gridATC(cc)

    tax0    = TAX_FUN(r*k0+winc)
    
	apr0    = GIR * k0 + z0 - tax0
	    
	IF (jc.eq.J1-1) THEN 
		CALL VINT_1R ! RETURNS vpr0 AND utilB0
	ELSE 
		CALL VINT_1  ! RETURNS vpr0 AND utilB0
	ENDIF
	
	vtemp0 = griduCL(cc,lc,hc) + beta_sv * vpr0 + beta_sv_B * utilB0
		
    IF (vtemp0>vtempC) THEN
		vtempC	= vtemp0
		ctemp_G	= cc
		GOTO 602
    ENDIF
	

ENDIF


!=======================
! CSEARCH_1 [BLOCK #3/3] 
!=======================

IF (ctemp_G < Nc) THEN  

	cc = ctemp_G + cskip
	
	k0   = x0 - gridATC(cc)

	IF (k0<-blim) GOTO 602

    tax0    = TAX_FUN(r*k0+winc) 
    
	apr0    = GIR * k0 + z0 - tax0
	    
	IF (jc.eq.J1-1) THEN 
		CALL VINT_1R ! RETURNS vpr0 AND utilB0
	ELSE 
		CALL VINT_1  ! RETURNS vpr0 AND utilB0
	ENDIF
	
	vtemp0 = griduCL(cc,lc,hc) + beta_sv * vpr0 + beta_sv_B * utilB0
		
    IF (vtemp0>vtempC) THEN
		vtempC	= vtemp0
		ctemp_G	= cc
		!GOTO 602
    ENDIF
	
ENDIF

GOTO 602

609 CONTINUE

! OUTPUT OF THIS ROUTINE: LSEARCH_1
! vtempC
! ctemp_G

ENDSUBROUTINE CSEARCH_1

ENDMODULE SEARCH_C