SUBROUTINE AGGREGATE
 
USE PARAMS
USE GLOBALS
USE FUNCTIONS
USE NUMERICAL_LIBRARIES   

IMPLICIT NONE

REAL(prec):: mea0
INTEGER:: bcc

!==================
! AGE GROUP 1 
!==================

DO jc = 1,J1-1

DO ac = 1,Na
x0 = grida_tr(ac)
tr = gridtr(ac)

DO ec = 1,Ne

    e	    = gride(ec)
    eff	    = grideff(jc)
    wage0	= w * e * eff 
    
    DO hc = 1,Nh
    DO ic = 1,Ni
    DO sc = 1,Ns
    
	    cc = cfun1_G(jc,ac,ec,hc,ic,sc)
	    cfun1_L(jc,ac,ec,hc,ic,sc) = gridc(cc)

	    lc = lfun1_G(jc,ac,ec,hc,ic,sc)
	    lfun1_L(jc,ac,ec,hc,ic,sc)= gridl(lc)
	    lefun1(jc,ac,ec,hc,ic,sc) = gridl(lc) * e * eff
	    
	    IF (lc.eq.1) THEN ! NO WORK
	        icc = 2
	        pc  = 2 
        ELSE ! WORK
            icc = ic
            pc  = 1
        ENDIF

	    winc  = wage0 * gridl(lc) 
	    lincfun1(jc,ac,ec,hc,ic,sc) = winc
	    
    	k0   = x0 - gridATC(cc)    	
	    kfun1(jc,ac,ec,hc,ic,sc)    = k0 
	    kincfun1(jc,ac,ec,hc,ic,sc) = r * k0 
    	
	    sswinc= MIN(winc,ssbase)
	    sstax = tauSS * sswinc
	    sstaxfun1(jc,ac,ec,hc,ic,sc) = sstax
	    
	    
        tax0    = TAX_FUN(r*k0+winc) +  tauMed * winc      
          
	    ytaxfun1(jc,ac,ec,hc,ic,sc) = TAX_FUN(r*k0+winc) 
	        
    	apr0    = GIR * k0 + winc + beq - tax0 - sstax
    	
    	temp = 0.0 
    	DO mc = 1,Nm
        	prm	 = gridmp(mc)  
	        apr  = apr0 - gridm(jc,hc,mc,icc,pc) ! NOTE: icc
    	    temp = temp + prm * apr  * (1.0 - sv(jc,hc))
    	ENDDO 
	    beqfun1(jc,ac,ec,hc,ic,sc) = temp
	    
	    trfun1(jc,ac,ec,hc,ic,sc) = tr
	        
    ENDDO ! sc
    ENDDO ! ic
    ENDDO ! hc
    
ENDDO ! ec
ENDDO ! ac
ENDDO ! jc


!==================
! AGE GROUP 2A
!==================

DO jc = J1,J2-1
DO ac = 1,Na

x0 = grida_tr(ac)
tr = gridtr(ac)

DO ec = 1,Ne

    e	    = gride(ec)
    eff	    = grideff(jc)
    wage0	= w * e * eff 

    DO hc = 1,Nh
    DO ic = 1,Ni
    DO sc = 1,Ns
    
	    cc = cfun2A_G(jc,ac,ec,hc,ic,sc)
	    cfun2A_L(jc,ac,ec,hc,ic,sc) = gridc(cc)

	    lc = lfun2A_G(jc,ac,ec,hc,ic,sc)
	    lfun2A_L(jc,ac,ec,hc,ic,sc)= gridl(lc)
	    lefun2A(jc,ac,ec,hc,ic,sc) = gridl(lc) * e * eff
	    
	    IF (lc.eq.1) THEN 
	        icc = 2
	        pc  = 2
        ELSE
            icc = ic
            pc  = 1
        ENDIF

	    winc = wage0 * gridl(lc) 
	    
	    lincfun2A(jc,ac,ec,hc,ic,sc) = winc
	    	    
    	k0   = x0 - gridATC(cc)    	
	    kfun2A(jc,ac,ec,hc,ic,sc)     = k0
	    kincfun2A(jc,ac,ec,hc,ic,sc)  = r * k0
    	
	    sswinc= MIN(winc,ssbase)
	    sstax = tauSS * sswinc
	    sstaxfun2A(jc,ac,ec,hc,ic,sc) = sstax    	
    	
	    ssfun2A(jc,ac,ec,hc,ic,sc) = ss_vec(sc)
    		
	    ETpen = 0.0
	    IF (jc.lt.NRA) THEN 
    	    IF (winc.gt.ETmax) THEN
	            ETpen =  MIN(ss,(winc - ETmax) * tauET) 
	        ENDIF
        ENDIF
        ETpenfun2A(jc,ac,ec,hc,ic,sc) = ETpen
               
        tax0    = TAX_FUN(r*k0+winc) +  tauMed * winc
        
	    ytaxfun2A(jc,ac,ec,hc,ic,sc) = TAX_FUN(r*k0+winc) 
	        	
        apr0    = GIR * k0 + winc + ss + beq - ETpen - tax0 - sstax
        
	    
       	temp = 0.0 
    	DO mc = 1,Nm
        	prm	 = gridmp(mc)  
	        apr  = apr0 - gridm(jc,hc,mc,icc,pc) ! NOTE: icc
    	    temp = temp + prm * apr * (1.0 - sv(jc,hc))
    	ENDDO 
	    beqfun2A(jc,ac,ec,hc,ic,sc) = temp
	    
	    trfun2A(jc,ac,ec,hc,ic,sc)  = tr

    ENDDO ! sc
    ENDDO ! ic
    ENDDO ! hc
    
ENDDO ! ec
ENDDO ! ac
ENDDO ! jc



!==================
! AGE GROUP 2B
!==================

DO jc = J1,J2-1
DO ac = 1,Na

x0 = grida_tr(ac)
tr = gridtr(ac)

DO ec = 1,Ne

    e	    = gride(ec)
    eff	    = grideff(jc)
    wage0	= w * e * eff 

    DO hc = 1,Nh
    DO ic = 1,Ni
    DO sc = 1,Ns
    
	    cc = cfun2B_G(jc,ac,ec,hc,ic,sc)
	    cfun2B_L(jc,ac,ec,hc,ic,sc) = gridc(cc)

	    lc = lfun2B_G(jc,ac,ec,hc,ic,sc)
	    lfun2B_L(jc,ac,ec,hc,ic,sc)= gridl(lc)
	    lefun2B(jc,ac,ec,hc,ic,sc) = gridl(lc) * e * eff
	    
	    IF (lc.eq.1) THEN 
	        icc = 2
	        pc  = 2
        ELSE
            icc = ic
            pc  = 1
        ENDIF

	    winc = wage0 * gridl(lc) 
	    lincfun2B(jc,ac,ec,hc,ic,sc) = winc
	    	    
    	k0   = x0 - gridATC(cc)    	
	    kfun2B(jc,ac,ec,hc,ic,sc)     = k0
	    kincfun2B(jc,ac,ec,hc,ic,sc)  = r * k0
    	
	    sswinc= MIN(winc,ssbase)
	    sstax = tauSS * sswinc
	    sstaxfun2B(jc,ac,ec,hc,ic,sc) = sstax    	
    	
        bcc = bfun2B_G(jc,ac,ec,hc,ic,sc) 
        
        IF (bcc.eq.1) THEN ! FIRST BENEFIT CLAIM TODAY
            ss = ssadj(jc) * ss_vec(sc)
        ELSE ! NOT CLAIM TODAY
            ss = 0.0
        ENDIF
	    ssfun2B(jc,ac,ec,hc,ic,sc) = ss
    		
	    ETpen = 0.0
	    IF (jc.lt.NRA) THEN 
	        IF (bcc.eq.1) THEN ! WORK WHILE RECEIVING SOCIAL SECURITY
    	        IF (winc.gt.ETmax) THEN
	                ETpen =  MIN(ss,(winc - ETmax) * tauET) 
	            ENDIF
	        ENDIF 
        ENDIF
        ETpenfun2B(jc,ac,ec,hc,ic,sc) = ETpen
               
        tax0    = TAX_FUN(r*k0+winc) +  tauMed * winc
        
	    ytaxfun2B(jc,ac,ec,hc,ic,sc) = TAX_FUN(r*k0+winc)   	
        
        apr0    = GIR * k0 + winc + ss + beq - ETpen - tax0 - sstax
        
	    
       	temp = 0.0 
    	DO mc = 1,Nm
        	prm	 = gridmp(mc)  
	        apr  = apr0 - gridm(jc,hc,mc,icc,pc) ! NOTE: icc
    	    temp = temp + prm * apr * (1.0 - sv(jc,hc))
    	ENDDO 
	    beqfun2B(jc,ac,ec,hc,ic,sc) = temp
	    
	    trfun2B(jc,ac,ec,hc,ic,sc)  = tr

    ENDDO ! sc
    ENDDO ! ic
    ENDDO ! hc
    
ENDDO ! ec
ENDDO ! ac
ENDDO ! jc


!==================
! AGE GROUP 3
!==================

DO jc = J2,Nj
DO ac = 1,Na

x0 = grida_tr(ac)
tr = gridtr(ac)

DO hc = 1,Nh
DO sc = 1,Ns

   	cc = cfun3_G(jc,ac,hc,sc)
    cfun3_L(jc,ac,hc,sc) = gridc(cc)
	
	k0 = x0 - gridATC(cc)    	
	kfun3(jc,ac,hc,sc)    = k0
	kincfun3(jc,ac,hc,sc) = r * k0
    
	ss = ss_vec(sc)
	ssfun3(jc,ac,hc,sc) = ss     
    
    tax0    = TAX_FUN(r*k0) 
    
	ytaxfun3(jc,ac,hc,sc) = tax0    	
	
	apr0    = GIR * k0 + ss + beq - tax0
		    

    temp = 0.0 
    DO mc = 1,Nm
        prm	 = gridmp(mc)  
	    apr  = apr0 - gridm(jc,hc,mc,1,1)
        temp = temp + prm * apr * (1.0 - sv(jc,hc))
    ENDDO 
	beqfun3(jc,ac,hc,sc) = temp    	
	    
    trfun3(jc,ac,hc,sc) = tr

ENDDO ! sc
ENDDO ! hc
ENDDO ! ac
ENDDO ! jc



!==============================================================
! AGGREGATE STATS
!==============================================================

IF (ind_PE.eq.0) THEN

    YY = TFP * ( KK ** ALPHA ) * ( LL ** (1.0 - ALPHA) )

ELSEIF (ind_PE.eq.1) THEN 

    LL = SUM(mea1*lefun1) + SUM(mea2A*lefun2A) + SUM(mea2B*lefun2B)
    KK = ( (w/(TFP*(1.0-ALPHA))) ** (1.0/ALPHA) ) * LL 
    YY = TFP * ( KK ** ALPHA ) * ( LL ** (1.0 - ALPHA) )

ENDIF


DD = Dratio * YY 
IF (ind_GGfix.eq.0) THEN
    GG = Gratio*YY 
ELSE
    GG = GGfix    
ENDIF


CCC = SUM(mea1*cfun1_L) + SUM(mea2A*cfun2A_L) + SUM(mea2B*cfun2B_L) + SUM(mea3*cfun3_L)
beq1 = (SUM(mea1*beqfun1) + SUM(mea2A*beqfun2A) + SUM(mea2B*beqfun2B) + SUM(mea3*beqfun3)) / PgrowthG
AA = SUM(mea1*kfun1) + SUM(mea2A*kfun2A) + SUM(mea2B*kfun2B) + SUM(mea3*kfun3)
KK1 = AA - DD 
LL1 = SUM(mea1*lefun1) + SUM(mea2A*lefun2A) + SUM(mea2B*lefun2B)


!================================
! TAX REVENUE
!================================

YTrev = SUM(mea1*ytaxfun1) + SUM(mea2A*ytaxfun2A) + SUM(mea2B*ytaxfun2B) + SUM(mea3*ytaxfun3)
Crev = tauc * CCC


!================================
! SOCIAL SECURITY 
!================================

SSrev = SUM(mea1*sstaxfun1)  + SUM(mea2A*sstaxfun2A) + SUM(mea2B*sstaxfun2B)
SSsp  = SUM(mea2A*ssfun2A)   + SUM(mea2B*ssfun2B)    + SUM(mea3*ssfun3) 
ETrev = SUM(mea2A*ETpenfun2A)+ SUM(mea2B*ETpenfun2B) 


!================================
! SOCIAL ASSISTANCE
!================================

TRsp = SUM(mea1*trfun1) + SUM(mea2A*trfun2A) + SUM(mea2B*trfun2B) + SUM(mea3*trfun3)

    
!================================
! MEDICARE 
!================================

MEDsp = 0.0
DO jc = jMed,Nj
DO hc = 1,Nh
    IF (jc.lt.J2) THEN 
        mea0 = SUM(mea2A(jc,:,:,hc,:,:))+ SUM(mea2B(jc,:,:,hc,:,:))
    ELSE
    	mea0 = SUM(mea3(jc,:,hc,:)) 
	ENDIF
	
	DO mc = 1,Nm
		MEDsp = MEDsp + mea0 * gridmp(mc) * gridm0(jc,hc,mc) 
	ENDDO ! mc
ENDDO ! hc
ENDDO ! jc
MEDsp = kap_med * MEDsp

MEDrev = tauMed * (SUM(mea1*lincfun1) + SUM(mea2A*lincfun2A) + SUM(mea2B*lincfun2B) ) &    ! MEDICARE TAX 
       + p_med * ( SUM(mea2A(jMed:J2-1,:,:,:,:,:)) + SUM(mea2B(jMed:J2-1,:,:,:,:,:)) + SUM(mea3) )   ! MEDICARE PREMIIUM 


Grev = SSrev + ETrev + YTrev + Crev + DD + MEDrev 
Gsp  = GG + (1.0 + r) * DD / AgrowthG + TRsp + SSsp + MEDsp 


!==========================================
! UPDATE HEALTH INSURANCE PREMIUM: p_hi1
!==========================================

temp  = 0.0 ! TOTAL HEALTH INSRUANCE COST (INITIALIZATION)
temp0 = 0.0 ! NUMBER OF PEOPLE COVERED BY HEALTH INSURANCE

DO jc = 1,J1-1
DO ac = 1,Na
DO ec = 1,Ne
DO hc = 1,Nh
DO sc = 1,Ns
    
    lc = lfun1_G(jc,ac,ec,hc,1,sc) ! IF ic=1, NOT ELIGIBLE TO BE COVERED
    
    IF (lc.gt.1) THEN 
        temp0 = temp0 + mea1(jc,ac,ec,hc,1,sc) 
        DO mc = 1,Nm
            temp = temp + gridm0(jc,hc,mc) * kap_hi * gridmp(mc) * mea1(jc,ac,ec,hc,1,sc)
        ENDDO ! mc
    ENDIF
        
ENDDO ! sc	   
ENDDO ! hc	    
ENDDO ! ec	    
ENDDO ! ac	    
ENDDO ! jc	    

    

DO jc = J1,jMed-1  
DO ac = 1,Na
DO ec = 1,Ne
DO hc = 1,Nh    
DO sc = 1,Ns

    ! GROUP 2A
    lc = lfun2A_G(jc,ac,ec,hc,1,sc) 
    
    IF (lc.gt.1) THEN 
        temp0 = temp0 + mea2A(jc,ac,ec,hc,1,sc) 
        DO mc = 1,Nm
            temp = temp + gridm0(jc,hc,mc) * kap_hi * gridmp(mc) * mea2A(jc,ac,ec,hc,1,sc)
        ENDDO ! mc
    ENDIF
    
    ! GROUP 2B    
    lc = lfun2B_G(jc,ac,ec,hc,1,sc)
    
    IF (lc.gt.1) THEN 
        temp0 = temp0 + mea2B(jc,ac,ec,hc,1,sc) 
        DO mc = 1,Nm
            temp = temp + gridm0(jc,hc,mc) * kap_hi * gridmp(mc) * mea2B(jc,ac,ec,hc,1,sc)
        ENDDO ! mc
    ENDIF
    
ENDDO ! sc	   
ENDDO ! hc	    
ENDDO ! ec	    
ENDDO ! ac	    
ENDDO ! jc	    

p_hi1 = temp/temp0






ENDSUBROUTINE AGGREGATE