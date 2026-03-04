SUBROUTINE EVALUATE
  
USE PARAMS
USE GLOBALS
USE FUNCTIONS
USE NUMERICAL_LIBRARIES   

IMPLICIT NONE

INTEGER:: iter
INTEGER,PARAMETER:: maxIter = 500

REAL(prec),PARAMETER:: adjK0   = 0.30
REAL(prec),PARAMETER:: adjL0   = 0.40
REAL(prec),PARAMETER:: adjB0   = 0.60 
REAL(prec),PARAMETER:: adjT0   = 0.10
REAL(prec),PARAMETER:: adjP0   = 0.60 

REAL(prec):: tolK   = 1.0e-3
REAL(prec):: tolL   = 1.0e-3
REAL(prec):: tolB   = 1.0e-3
REAL(prec):: tolT   = 1.0e-3
REAL(prec):: tolP   = 1.0e-3

REAL(prec):: errK,errL,errB,errT,errP


REAL(prec):: adjK,adjL,adjB,adjT,adjP
REAL(prec):: adjALL = 0.6

adjK = adjK0 * adjALL
adjL = adjL0 * adjALL
adjB = adjB0 * adjALL

adjT = adjT0 * adjALL
adjP = adjP0 * adjALL

	
! INITIAL GUESSES
KK		= KK0
LL		= LL0
tauX	= tauX0
beq		= beq0



OPEN(300,file = 'OUT_SS_log.txt',STATUS ='UNKNOWN')
REWIND(300)

WRITE(300, '(a)') ' ' 
WRITE(300, '(a)') ' ITER       errK         errL        errB        errT        errP      KK'
WRITE(300, '(a)') '===========================================================================================' 



DO iter = 1,maxIter

PRINT '(a)', '======================================================'
PRINT '(a,i4,a,i4)', 'NOW DOING ITERATION #', iter,' /',maxIter
PRINT '(a)', ' '



! COMPUTE PRICES
r = TFP *      ALPHA  * (KK ** (ALPHA-1.0)) * (LL ** (1.0-ALPHA)) - DELTA
w = TFP * (1.0-ALPHA) * (KK **  ALPHA     ) * (LL **     -ALPHA )

IF (ind_PE.eq.1) THEN 

    IF (ind_sv.eq.1) THEN 
        
        r =  0.05537 
        w =  2.25193               

    ELSEIF (ind_sv.eq.2) THEN 
    
        r =  0.05856
        w =  2.15998
        
    ENDIF
    
ENDIF

! GROSS INTEREST RATE
GIR = 1.0 + r 


!=============================================
! SOLVE HOUSEHOLD PROBLEM
!=============================================



IF ((ind_exp.eq.0).or.(ind_exp.eq.11)) THEN

    ss_vec  = ss_vec0   
    ss_max  = ss_max0

ENDIF

 

CALL HOUSEHOLD




!=============================================
! COMPUTE INVARIANT DISTRIBUTION
!=============================================

CALL DISTRIBUTION
	

	

!=============================================
! COMPUTE AGGREGATE STATISTICS
!=============================================

CALL  AGGREGATE

IF (ind_PE.eq.1) THEN 
    KK = KK1 
    LL = LL1
ENDIF

!=============================================
! CALIBRATE PARAMETERS
!=============================================

IF (ind_calibrate.eq.1) THEN
	CALL CALIBRATE
ENDIF


! COMPUTE ERRORS 
errK = ABS(KK1-KK)  /YY
errL = ABS(LL1-LL)  /YY
errB = ABS(beq1-beq)/YY
errT = ABS(Grev-Gsp)/YY
errP = ABS(p_hi1-p_hi)

IF (ind_PE.eq.1) THEN 
    errK = 0.0
    errL = 0.0
ENDIF



PRINT '(a)', 'ITERATION ERRORS: '
PRINT '(a,f15.10,a,f12.8)','    errK',errK,'   K    ',KK
PRINT '(a,f15.10,a,f12.8)','    errL',errL,'   L    ',LL
PRINT '(a,f15.10,a,f12.8)','    errB',errB,'   beq  ',beq
PRINT '(a,f15.10,a,f12.8)','    errT',errT,'   tauX ',tauX
PRINT '(a,f15.10,a,f12.8)','    errP',errP,'   p_hi ',p_hi
PRINT '(a)',' '
PRINT '(a)', '======================================================'
PRINT '(a)', ' '


WRITE(300,'(i4,10f14.10)') iter,errK,errL,errB,errT,errP,KK


! CHECK CONVERGENCE
IF ( (errK>tolK).OR.(errL>tolL).OR.(errB>tolB).OR.(errT>tolT).OR.(errP>tolP) ) THEN
	
	IF (iter.lt.maxIter) THEN 

	    KK	 = (1.0 - adjK) * KK   + adjK * KK1
        LL	 = (1.0 - adjL) * LL   + adjL * LL1
        beq  = (1.0 - adjB) * beq  + adjB * beq1
	    tauX = tauX  + adjT * (Gsp - Grev) 
	    p_hi = (1.0 - adjP) * p_hi + adjP * p_hi1	    
	    
        DO jc = 1,jMed-1
        DO hc = 1,Nh
        DO mc = 1,Nm
            gridm(jc,hc,mc,1,1) = gridm0(jc,hc,mc)*(1.0 - kap_hi) + p_hi
        ENDDO ! mc
        ENDDO ! hc
        ENDDO ! jc

	ENDIF

ELSE

	PRINT '(a,i5,a)', 'CONVERGENCE ACHIEVED IN', iter,' ITERATIONS'
	PRINT '(a)', '==============================================='
	PRINT '(a)',' ' 
	GOTO 123

ENDIF


ENDDO ! iter




PRINT '(a)', '==============================================='
PRINT '(a)', 'MAXIMUM NUMBER OF ITERATION EXCEEDED'
PRINT '(a)', 'FINAL ERRORS: '
PRINT '(a,f12.5)','    errK',errK
PRINT '(a,f12.5)','    errL',errL
PRINT '(a,f12.5)','    errB',errB
PRINT '(a,f12.5)','    errT',errT
PRINT '(a,f12.5)','    errP',errP
PRINT '(a)', '==============================================='
PRINT '(a)', ' '


WRITE(300, '(a)') ' ' 
WRITE(300, '(a)') '==============================================='
WRITE(300, '(a)') 'MAXIMUM NUMBER OF ITERATION EXCEEDED'
WRITE(300, '(a)') 'FINAL VALUES: '
WRITE(300, '(a,f15.10)') 'KK    ',KK
WRITE(300, '(a,f15.10)') 'LL    ',LL
WRITE(300, '(a,f15.10)') 'beq   ',beq
WRITE(300, '(a,f15.10)') 'tauX  ',tauX
WRITE(300, '(a,f15.10)') 'p_hi  ',p_hi
WRITE(300, '(a)') '==============================================='
WRITE(300, '(a)') ' ' 
CLOSE(300)


123 CONTINUE


	    

ENDSUBROUTINE EVALUATE