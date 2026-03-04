SUBROUTINE DISTRIBUTION

! THIS SUBROUTINE COMPUTES THE DISTRIBUTION 

 
USE PARAMS
USE GLOBALS
USE FUNCTIONS
USE NUMERICAL_LIBRARIES   

IMPLICIT NONE

REAL(prec):: sv0,pe0

REAL(prec):: mea0 
REAL(prec):: err
REAL(prec),DIMENSION(Nj):: errJ
INTEGER:: bcc


!========================================
! INITIALIZATION
!========================================

mea1  = 0.0d0
mea2A = 0.0d0
mea2B = 0.0d0
mea3  = 0.0d0
        

!========================================
! AGE : 1 : INITIALIZATION
!========================================
 
DO ec = 1,Ne
    mea1(1,ac_zero,ec,1,1,1) = meaJ(1) *      frac_hi  * (1.0-frac_h0) * pe_ss(ec)
    mea1(1,ac_zero,ec,1,2,1) = meaJ(1) * (1.0-frac_hi) * (1.0-frac_h0) * pe_ss(ec)
    
    mea1(1,ac_zero,ec,2,1,1) = meaJ(1) *      frac_hi  *      frac_h0  * pe_ss(ec)
    mea1(1,ac_zero,ec,2,2,1) = meaJ(1) * (1.0-frac_hi) *      frac_h0  * pe_ss(ec)
ENDDO ! ec


!================================================================
! AGE : WORKERS : from 1 to J1-1
!================================================================

DO jc = 1,J1-1
DO ac = 1,Na
DO ec = 1,Ne

	e		= gride(ec)
	eff		= grideff(jc)
	wage0	= w * e * eff 
	
    DO hc = 1,Nh
    sv0 = sv(jc,hc)
    DO ic = 1,Ni
    DO sc = 1,Ns

	    mea0 = sv0 * mea1(jc,ac,ec,hc,ic,sc) / PgrowthG	 ! SURVIVING MEASURE (TAKING INTO ACCOUNT POP GROWTH)

	    cc		= cfun1_G(jc,ac,ec,hc,ic,sc)
	    lc      = lfun1_G(jc,ac,ec,hc,ic,sc)

        	    
	    IF (lc.eq.1) THEN ! NO WORK 
	        icc = 2
	        pc  = 2 
        ELSE ! WORK
            icc = ic
            pc  = 1
        ENDIF
            		
	    k0      = grida_tr(ac) - gridATC(cc)
	   
	    winc    = wage0 * gridl(lc) 
	    
        tax0    = TAX_FUN(r*k0+winc) +  tauMed * winc
	    sswinc  = MIN(winc,ssbase)
	    sstax   = tauSS * sswinc

	    apr0    = GIR * k0 + winc + beq - tax0 - sstax
	    	    	 
    	ssbal = (grids(sc)*REAL(jc-1)+sswinc)/REAL(jc)
        
        IF (ssbal.gt.ssbase) THEN 
            ssbal   = ssbase 
        ENDIF

	    CALL FIND_SCC
    	
        DO mc = 1,Nm

	        prm	= gridmp(mc)  
	        apr = apr0 - gridm(jc,hc,mc,icc,pc) ! NOTE: icc
    	    
            CALL FIND_ACC
        	
        	DO ecc = 1,Ne
    	
	            pe0 = Peta(ec,ecc)
	            
	            DO hcc = 1,Nh
	            
	                IF (jc.le.J1-2) THEN 

        		        mea1(jc+1,acc1,ecc,hcc,ic,scc1)   = mea1(jc+1,acc1,ecc,hcc,ic,scc1)   + prm * Ph(jc,hc,hcc) * (1.0 - dA) * (1.0 - dS) * pe0 * mea0 
	        	        mea1(jc+1,acc2,ecc,hcc,ic,scc1)   = mea1(jc+1,acc2,ecc,hcc,ic,scc1)   + prm * Ph(jc,hc,hcc) *        dA  * (1.0 - dS) * pe0 * mea0 
		                mea1(jc+1,acc1,ecc,hcc,ic,scc2)   = mea1(jc+1,acc1,ecc,hcc,ic,scc2)   + prm * Ph(jc,hc,hcc) * (1.0 - dA) *        dS  * pe0 * mea0 
		                mea1(jc+1,acc2,ecc,hcc,ic,scc2)   = mea1(jc+1,acc2,ecc,hcc,ic,scc2)   + prm * Ph(jc,hc,hcc) *        dA  *        dS  * pe0 * mea0
		                ! FIXED (icc->ic)

                    ELSE ! jc.eq.J1-1 : NEXT PERIOD, NOT CLAIMED BENEFIT YET (GROUP B)
                        
    		            mea2B(jc+1,acc1,ecc,hcc,ic,scc1) = mea2B(jc+1,acc1,ecc,hcc,ic,scc1) + prm * Ph(jc,hc,hcc) * (1.0 - dA) * (1.0 - dS) * pe0 * mea0 
	    	            mea2B(jc+1,acc2,ecc,hcc,ic,scc1) = mea2B(jc+1,acc2,ecc,hcc,ic,scc1) + prm * Ph(jc,hc,hcc) *        dA  * (1.0 - dS) * pe0 * mea0 
		                mea2B(jc+1,acc1,ecc,hcc,ic,scc2) = mea2B(jc+1,acc1,ecc,hcc,ic,scc2) + prm * Ph(jc,hc,hcc) * (1.0 - dA) *        dS  * pe0 * mea0 
		                mea2B(jc+1,acc2,ecc,hcc,ic,scc2) = mea2B(jc+1,acc2,ecc,hcc,ic,scc2) + prm * Ph(jc,hc,hcc) *        dA  *        dS  * pe0 * mea0
		                ! FIXED (icc->ic)
                    
                    ENDIF ! jc.le.J1-2 OR jc.eq.J1-1                  
                                                		    
		        ENDDO ! hcc
    		
		    ENDDO ! ecc

	    ENDDO ! mc

    ENDDO ! sc
    ENDDO ! ic
    ENDDO ! hc
    
ENDDO ! ec
ENDDO ! ac
ENDDO ! jc


!===============================================
! AGE GROUP 2 : from J1 to J2-1
!===============================================


DO jc = J1,J2-1
DO ac = 1,Na
DO ec = 1,Ne

	e		= gride(ec)
	eff		= grideff(jc)
	wage0	= w * e * eff 
	
    DO hc = 1,Nh
    sv0 = sv(jc,hc)
    
    DO ic = 1,Ni
    DO sc = 1,Ns
    
    
        !======================================
        ! GROUP A : ALREADY CLAIMED SS BENEFIT
        !======================================

	    mea0    = sv0 * mea2A(jc,ac,ec,hc,ic,sc) / PgrowthG ! SURVIVING MEASURE (TAKING INTO ACCOUNT POP GROWTH)
	    
	    cc		= cfun2A_G(jc,ac,ec,hc,ic,sc)
	    lc      = lfun2A_G(jc,ac,ec,hc,ic,sc)
	    
	    IF (lc.eq.1) THEN ! NO WORK
	        icc = 2
	        pc  = 2
        ELSE ! WORK
            icc = ic
            pc  = 1
        ENDIF
        	    
    	k0      = grida_tr(ac) - gridATC(cc) 
	    
       	winc    = wage0 * gridl(lc) 
    	
        tax0    = TAX_FUN(r*k0+winc) +  tauMed * winc
    	
    	sswinc  = MIN(winc,ssbase)
	    sstax   = tauSS * sswinc
	    
    	!==============
    	! ss AND ETpen
    	!==============
    	! scc = sc UNLESS SUBJECT TO EARNINGS TEST
	    scc1 = sc
        scc2 = sc 
        dS   = 0.0
    	
    	
        ss = ss_vec(sc)              
	    ETpen = 0.0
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
    	
    	apr0   = GIR * k0 + winc + ss + beq - ETpen - tax0 - sstax
    	
        DO mc = 1,Nm

	        prm	= gridmp(mc)  
	        apr = apr0 - gridm(jc,hc,mc,icc,pc) ! NOTE: icc
            				
            CALL FIND_ACC
                ! INPUT:  apr
                ! OUTPUT: acc1 (wp 1.0-dA) AND acc2 (wp dA)
             
            DO hcc = 1,Nh
                
                IF (jc.eq.J2-1) THEN 

                    mea3(jc+1,acc1,hcc,scc1) = mea3(jc+1,acc1,hcc,scc1) + (1.0-dA) * (1.0-dS) * prm * Ph(jc,hc,hcc) * mea0  
                    mea3(jc+1,acc1,hcc,scc2) = mea3(jc+1,acc1,hcc,scc2) + (1.0-dA) *      dS  * prm * Ph(jc,hc,hcc) * mea0  
                    
                    mea3(jc+1,acc2,hcc,scc1) = mea3(jc+1,acc2,hcc,scc1) +      dA  * (1.0-dS) * prm * Ph(jc,hc,hcc) * mea0   
                    mea3(jc+1,acc2,hcc,scc2) = mea3(jc+1,acc2,hcc,scc2) +      dA  *      dS  * prm * Ph(jc,hc,hcc) * mea0   
                       
                 ELSE ! jc<J2-1
                 
                    DO ecc = 1,Ne                        
                        mea2A(jc+1,acc1,ecc,hcc,ic,scc1) = mea2A(jc+1,acc1,ecc,hcc,ic,scc1) + (1.0-dA) * (1.0-dS) * prm * Ph(jc,hc,hcc) * Peta(ec,ecc) * mea0
                        mea2A(jc+1,acc1,ecc,hcc,ic,scc2) = mea2A(jc+1,acc1,ecc,hcc,ic,scc2) + (1.0-dA) *      dS  * prm * Ph(jc,hc,hcc) * Peta(ec,ecc) * mea0                        
                        
                        mea2A(jc+1,acc2,ecc,hcc,ic,scc1) = mea2A(jc+1,acc2,ecc,hcc,ic,scc1) +      dA  * (1.0-dS) * prm * Ph(jc,hc,hcc) * Peta(ec,ecc) * mea0   
                        mea2A(jc+1,acc2,ecc,hcc,ic,scc2) = mea2A(jc+1,acc2,ecc,hcc,ic,scc2) +      dA  *      dS  * prm * Ph(jc,hc,hcc) * Peta(ec,ecc) * mea0   
               
                    ENDDO ! ecc
                 
                 ENDIF ! jc = OR < J2-1  
                
            ENDDO ! hcc

        ENDDO ! mc
        
        
        
        !======================================
        ! GROUP B : NOT CLAIMED SS BENEFIT YET
        !======================================
        mea0    = sv0 * mea2B(jc,ac,ec,hc,ic,sc) / PgrowthG ! SURVIVING MEASURE (TAKING INTO ACCOUNT POP GROWTH)
	    
	    cc		= cfun2B_G(jc,ac,ec,hc,ic,sc)
	    lc      = lfun2B_G(jc,ac,ec,hc,ic,sc)
	    
	    IF (lc.eq.1) THEN ! NO WORK
	        icc = 2
	        pc  = 2
        ELSE ! WORK
            icc = ic 
            pc  = 1
        ENDIF
        	    
    	k0      = grida_tr(ac) - gridATC(cc) 

       	winc    = wage0 * gridl(lc) 

        tax0    = TAX_FUN(r*k0+winc) +  tauMed * winc    	
    	sswinc  = MIN(winc,ssbase)
	    sstax   = tauSS * sswinc
	    

        bcc     = bfun2B_G(jc,ac,ec,hc,ic,sc) ! bcc=1 (CLAIM TODAY) OR 2 (NOT CLAIM TODAY) 
	        
	    ! DEFINE ss/ETpen/scc1/scc2 FOR bcc=1 OR 2     
        IF (bcc.eq.1) THEN  ! CLAIM TODAY  
            
   	        !==============
   	        ! ss AND ETpen
   	        !==============
            ss = ssadj(jc) * ss_vec(sc)
            IF (ss.gt.ss_max) THEN ! THIS CANNOT HAPPEN WITH POSITIVE PROBABILITY 
                ss = ss_max
            ENDIF         
            ssbal_REV = ss ! REVISED BELOW **IF** SUBJECT TO EARNINGS TEST         
                
            ETpen = 0.0
            IF (jc.lt.NRA) THEN 
                IF ((winc.gt.ETmax).and.(ss.gt.0.0)) THEN
                    
                    ETpen =  MIN(ss,(winc - ETmax) * tauET) 
        	        ss_pr = ss *( 1.0 + ssadj(jc+1) * (ETpen/ss)*(ssadj(jc+1)/ssadj(jc)-1.0) )     	 
                    
    	            IF (ss_pr.gt.ss_max) THEN 
    	                ss_pr = ss_max ! CANNOT EXCEED THE MAX BENEFIT (THIS WON'T HAPPEN WITH POSITIVE PROB)
    	            ENDIF  
    	            
	                ssbal_REV = ss_pr           
	                
                ENDIF
            ENDIF
            
            ssbal_REV = ss
                
            CALL FIND_SCC_REV      
                ! INPUT:  ssbal_REV (BENEFIT)
                ! OUTPUT: scc1 (wp 1.0-dS) AND scc2 (wp dS)       
            
        ELSE ! bcc=2 NOT CLAIM TODAY
                
            !==============
            ! ss AND ETpen
            !==============
            ss    = 0.0
                
            ETpen = 0.0
                                
	        ssbal = (grids(sc)*REAL(jc-1)+sswinc)/REAL(jc)
                
            IF (ssbal.gt.ssbase) THEN 
                ssbal   = ssbase 
            ENDIF
            
            IF (jc.eq.J2-1) THEN ! FIRST CLAIM AT AGE J2 (IN THE NEXT PERIOD)                                    
	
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
                    
            ELSE
        
        	    CALL FIND_SCC 
        	        ! INPUT:  ssbal 
        	        ! OUTPUT: scc1 (wp 1.0-dS) AND scc2 (wp dS)
                
            ENDIF
                
        ENDIF ! bcc.eq.1 OR 2 : CLAIM TODAY OR NOT	            	
    	
    	apr0   = GIR * k0 + winc + ss + beq - ETpen - tax0 - sstax
    	
        DO mc = 1,Nm

	        prm	= gridmp(mc)  
	        apr = apr0 - gridm(jc,hc,mc,icc,pc) ! NOTE: icc
            				
            CALL FIND_ACC
                ! INPUT:  apr
                ! OUTPUT: acc1 (wp 1.0-dA) AND acc2 (wp dA)
             
            DO hcc = 1,Nh
                
                IF (jc.eq.J2-1) THEN 

                    mea3(jc+1,acc1,hcc,scc1) = mea3(jc+1,acc1,hcc,scc1) + (1.0-dA) * (1.0-dS) * prm * Ph(jc,hc,hcc) * mea0
                    mea3(jc+1,acc2,hcc,scc1) = mea3(jc+1,acc2,hcc,scc1) +      dA  * (1.0-dS) * prm * Ph(jc,hc,hcc) * mea0   
                    mea3(jc+1,acc1,hcc,scc2) = mea3(jc+1,acc1,hcc,scc2) + (1.0-dA) *      dS  * prm * Ph(jc,hc,hcc) * mea0
                    mea3(jc+1,acc2,hcc,scc2) = mea3(jc+1,acc2,hcc,scc2) +      dA  *      dS  * prm * Ph(jc,hc,hcc) * mea0 
                    
                 ELSE ! jc<J2-1
                 
                    DO ecc = 1,Ne
                        
                        IF (bcc.eq.1) THEN ! CLAIM TODAY: GROUP A TOMORROW
                     
                            mea2A(jc+1,acc1,ecc,hcc,ic,scc1) = mea2A(jc+1,acc1,ecc,hcc,ic,scc1) + (1.0-dA) * (1.0-dS) * prm * Ph(jc,hc,hcc) * Peta(ec,ecc) * mea0
                            mea2A(jc+1,acc2,ecc,hcc,ic,scc1) = mea2A(jc+1,acc2,ecc,hcc,ic,scc1) +      dA  * (1.0-dS) * prm * Ph(jc,hc,hcc) * Peta(ec,ecc) * mea0   
                            mea2A(jc+1,acc1,ecc,hcc,ic,scc2) = mea2A(jc+1,acc1,ecc,hcc,ic,scc2) + (1.0-dA) *      dS  * prm * Ph(jc,hc,hcc) * Peta(ec,ecc) * mea0
                            mea2A(jc+1,acc2,ecc,hcc,ic,scc2) = mea2A(jc+1,acc2,ecc,hcc,ic,scc2) +      dA  *      dS  * prm * Ph(jc,hc,hcc) * Peta(ec,ecc) * mea0      

                        ELSE ! NOT CLAIM TODAY: GROUP B TOMORROW
                     
                            mea2B(jc+1,acc1,ecc,hcc,ic,scc1) = mea2B(jc+1,acc1,ecc,hcc,ic,scc1) + (1.0-dA) * (1.0-dS) * prm * Ph(jc,hc,hcc) * Peta(ec,ecc) * mea0
                            mea2B(jc+1,acc2,ecc,hcc,ic,scc1) = mea2B(jc+1,acc2,ecc,hcc,ic,scc1) +      dA  * (1.0-dS) * prm * Ph(jc,hc,hcc) * Peta(ec,ecc) * mea0   
                            mea2B(jc+1,acc1,ecc,hcc,ic,scc2) = mea2B(jc+1,acc1,ecc,hcc,ic,scc2) + (1.0-dA) *      dS  * prm * Ph(jc,hc,hcc) * Peta(ec,ecc) * mea0
                            mea2B(jc+1,acc2,ecc,hcc,ic,scc2) = mea2B(jc+1,acc2,ecc,hcc,ic,scc2) +      dA  *      dS  * prm * Ph(jc,hc,hcc) * Peta(ec,ecc) * mea0          
                                                
                        ENDIF                    
                        
                    ENDDO ! ecc
                 
                 ENDIF ! jc = OR < J2-1  
                
            ENDDO ! hcc

        ENDDO ! mc
    
    ENDDO ! sc
    ENDDO ! ic
    ENDDO ! hc
    
ENDDO ! ec
ENDDO ! ac
ENDDO ! jc



!===================================================
! AGE GROUP 3 : FULLY RETIRED : from J2 to Nj-1
!===================================================

DO jc = J2,Nj-1
DO ac = 1,Na
DO hc = 1,Nh
sv0 = sv(jc,hc)

DO sc = 1,Ns

	mea0    = sv0 * mea3(jc,ac,hc,sc) / PgrowthG ! SURVIVING MEASURE (TAKING INTO ACCOUNT POP GROWTH)

    cc		= cfun3_G(jc,ac,hc,sc)

	ss      = ss_vec(sc)		
	k0      = grida_tr(ac) - gridATC(cc)
	    
    tax0    = TAX_FUN(r*k0) 
    
	apr0    = GIR * k0 - tax0 + ss + beq
	
    DO mc = 1,Nm
    	
        prm = gridmp(mc)
        
        apr = apr0 - gridm(jc,hc,mc,1,1)
    	    
        CALL FIND_ACC 
            
	    DO hcc = 1,Nh    
            
	        mea3(jc+1,acc1,hcc,sc) = mea3(jc+1,acc1,hcc,sc) + Ph(jc,hc,hcc) * prm *  (1.0-dA) * mea0 
	        mea3(jc+1,acc2,hcc,sc) = mea3(jc+1,acc2,hcc,sc) + Ph(jc,hc,hcc) * prm *       dA  * mea0
	    
	    ENDDO ! hcc
    	
    ENDDO ! mc


ENDDO ! sc
ENDDO ! hc
ENDDO ! ac
ENDDO ! jc


!===========================================================
! CHECK
!===========================================================
err = sum(mea1)+sum(mea2A)+sum(mea2B)+sum(mea3)-1.0




!================================
! KILL ROUNDING ERRORS
!================================
temp  = sum(mea1)+sum(mea2A)+sum(mea2B)+sum(mea3)
mea1  = mea1 / temp
mea2A = mea2A/ temp
mea2B = mea2B/ temp
mea3  = mea3 / temp



ENDSUBROUTINE DISTRIBUTION