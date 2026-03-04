MODULE SEARCH_B

USE PARAMS
USE GLOBALS
USE FUNCTIONS
USE NUMERICAL_LIBRARIES   

USE SEARCH_L
USE SEARCH_VINT

IMPLICIT NONE

CONTAINS

! (BSEARCH) FIND OPTIMAL BENEFIT CLAIM CHOICE (1 CLAIM, 2 NO CLAIM) 
!	-- BSEARCH
!
!=========================================================
SUBROUTINE BSEARCH
!=========================================================
! [AGE GROUP 2B] 
! NOT YET CLAIMED IN THE PAST (GROUP B TODAY)
! FIND CLAIM DECISION (GROUP A OR B TOMORROW)
!=========================================================

!===================================
! [1] CLAIM TODAY (GROUP A TOMORROW)
!===================================

! BENEFIT RECEIVED TODAY (**IF** CLAIMING TODAY)
ss = ssadj(jc) * ss_vec(sc) 
IF (ss.gt.ss_max) THEN ! THIS CANNOT HAPPEN WITH POSITIVE PROBABILITY 
    ss = ss_max
ENDIF        

ssbal_REV = ss
    	
CALL FIND_SCC_REV
    ! INPUT:  ssbal_REV (BENEFIT)
    ! OUTPUT: scc1 (wp 1.0-dS) AND scc2 (wp dS) 
    !         (PAST INCOME STATE TOMORROW THAT IMPLIES THE BENEFIT OF ssbal_REV)
	
scc1x = scc1
scc2x = scc2

CALL LSEARCH_2BA
    ! OUTPUT: 
    !    vmax_BA : VALUE OF CLAIMING TODAY
    !    cmax_G_BA
    !    lmax_G_BA



!========================================       
! [2] NOT CLAIM TODAY (GROUP B TOMORROW)
!========================================

!NOTE: ssbal DEFINED AND FIND_SCC CALLED IN LSEARCH_2BB
CALL LSEARCH_2BB
    ! OUTPUT: 
    !    vmax_BB : VALUE OF **NOT** CLAIMING TODAY
    !    cmax_G_BB
    !    lmax_G_BB


!===================================       
! OPTIMAL CLAIM DECISION
!===================================

IF (vmax_BA.gt.vmax_BB) THEN  ! CLAIM TODAY

    vfun2B(jc,ac,ec,hc,ic,sc)   = vmax_BA
    cfun2B_G(jc,ac,ec,hc,ic,sc) = cmax_G_BA
    lfun2B_G(jc,ac,ec,hc,ic,sc) = lmax_G_BA
    bfun2B_G(jc,ac,ec,hc,ic,sc) = 1 

ELSE ! NOT CLAIM TODAY

    vfun2B(jc,ac,ec,hc,ic,sc)   = vmax_BB
    cfun2B_G(jc,ac,ec,hc,ic,sc) = cmax_G_BB
    lfun2B_G(jc,ac,ec,hc,ic,sc) = lmax_G_BB
    bfun2B_G(jc,ac,ec,hc,ic,sc) = 2 

ENDIF


ENDSUBROUTINE BSEARCH



ENDMODULE SEARCH_B