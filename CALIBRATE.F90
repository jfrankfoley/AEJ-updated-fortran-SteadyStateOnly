SUBROUTINE CALIBRATE

USE PARAMS
USE GLOBALS
USE FUNCTIONS
USE NUMERICAL_LIBRARIES   

IMPLICIT NONE


REAL(prec):: mea0 
REAL(prec):: temp_mea0,temp_mea1,temp_mea2
REAL(prec):: temp_p0,temp_p1,temp_p2


INTEGER,PARAMETER:: Nk=1000
REAL(prec)::kdist(Nk)
REAL(prec)::gridk(Nk)
REAL(prec):: Kincr
REAL(prec),PARAMETER:: kmax = amax
INTEGER:: kc
REAL(prec):: tempA0,tempA1

! INITIALIZATION
temp  = 0.0
temp1 = 0.0

DO jc = 1,J1-1
DO ac = 1,Na
DO ec = 1,Ne
DO hc = 1,Nh
DO ic = 1,Ni
DO sc = 1,Ns

    lc   = lfun1_G(jc,ac,ec,hc,ic,sc)
    mea0 = mea1(jc,ac,ec,hc,ic,sc)
    IF (lc.gt.1) THEN
        temp    = temp + gridl(lc) * mea0
        temp1   = temp1 + mea0
    ENDIF
    
ENDDO ! sc
ENDDO ! ic
ENDDO ! hc
ENDDO ! ec
ENDDO ! ac
ENDDO ! jc

DO jc = J1,J2-1
DO ac = 1,Na
DO ec = 1,Ne
DO hc = 1,Nh
DO ic = 1,Ni
DO sc = 1,Ns

    lc   = lfun2A_G(jc,ac,ec,hc,ic,sc)
    mea0 = mea2A(jc,ac,ec,hc,ic,sc)
    IF (lc.gt.1) THEN
        temp    = temp + gridl(lc) * mea0
        temp1   = temp1 + mea0
    ENDIF
    
    lc   = lfun2B_G(jc,ac,ec,hc,ic,sc)
    mea0 = mea2B(jc,ac,ec,hc,ic,sc)
    IF (lc.gt.1) THEN ! CONDITIONAL ON WORKING
        temp    = temp + gridl(lc) * mea0
        temp1   = temp1 + mea0
    ENDIF
    
ENDDO ! sc
ENDDO ! ic
ENDDO ! hc
ENDDO ! ec
ENDDO ! ac
ENDDO ! jc

avgHour = temp/temp1



temp = SUM(kfun3(56:Nj,:,:,:)*mea3(56:Nj,:,:,:)) / SUM(mea3(56:Nj,:,:,:))  
aratio75 = temp/AA


gridk   = (/ ( ( FLOAT(i-1) * kmax ) /FLOAT(Nk-1), i=1,Nk ) /) 
kINCR  = kmax / REAL(Nk-1)

kdist = 0.0 ! INITIALIZATION

DO ac = 1,Na
DO ec = 1,Ne
DO hc = 1,Nh
DO ic = 1,Ni
DO sc = 1,Ns

    DO jc = 1,J1-1
        mea0  = mea1(jc,ac,ec,hc,ic,sc)
        k0    = kfun1(jc,ac,ec,hc,ic,sc)  
        ind   = INT(k0/kINCR) + 1    
        IF (ind.gt.Nk) ind=Nk        
        kdist(ind) = kdist(ind) + mea0
    ENDDO ! jc
    
    DO jc = J1,J2-1
        mea0  = mea2A(jc,ac,ec,hc,ic,sc) 
        k0    = kfun2A(jc,ac,ec,hc,ic,sc)   
        ind   = INT(k0/kINCR) + 1    
        IF (ind.gt.Nk) ind=Nk        
        kdist(ind) = kdist(ind) + mea0
        
        mea0  = mea2B(jc,ac,ec,hc,ic,sc)
	    k0    = kfun2B(jc,ac,ec,hc,ic,sc)     
        ind   = INT(k0/kINCR) + 1    
        IF (ind.gt.Nk) ind=Nk        
        kdist(ind) = kdist(ind) + mea0
    ENDDO ! jc
    
ENDDO ! sc
ENDDO ! ic
ENDDO ! hc    
ENDDO ! ec
ENDDO ! ac


DO jc = J2,Nj
DO ac = 1,Na
DO hc = 1,Nh
DO sc = 1,Ns

    mea0  = mea3(jc,ac,hc,sc)
    k0    = kfun3(jc,ac,hc,sc)
    ind   = INT(k0/kINCR) + 1    
    IF (ind.gt.Nk) ind=Nk        
    kdist(ind) = kdist(ind) + mea0
    
ENDDO ! sc
ENDDO ! hc
ENDDO ! ac
ENDDO ! jc

DO kc=1,Nk
    IF (sum(kdist(1:kc)).gt.0.5) EXIT
ENDDO
tempA0=gridk(kc)


! COMPUTE tempA1: MEDIAN FOR 75 AND UP
kdist = 0.0 ! INITIALIZATION
DO jc = 56,Nj
DO ac = 1,Na
DO hc = 1,Nh
DO sc = 1,Ns

    mea0  = mea3(jc,ac,hc,sc)
    k0    = kfun3(jc,ac,hc,sc)
    ind   = INT(k0/kINCR) + 1    
    IF (ind.gt.Nk) ind=Nk        
    kdist(ind) = kdist(ind) + mea0
    
ENDDO ! sc
ENDDO ! hc
ENDDO ! ac
ENDDO ! jc
kdist = kdist/SUM(kdist)


DO kc=1,Nk
    IF (sum(kdist(1:kc)).gt.0.5) EXIT
ENDDO
tempA1=gridk(kc)


temp0=0.0
temp1=0.0
temp2=0.0

temp_mea0=0.0
temp_mea1=0.0
temp_mea2=0.0

DO jc = 41,J1-1
DO ac = 1,Na
DO ec = 1,Ne
DO hc = 1,Nh
DO ic = 1,Ni
DO sc = 1,Ns

    lc   = lfun1_G(jc,ac,ec,hc,ic,sc)
    mea0 = mea1(jc,ac,ec,hc,ic,sc)

    temp0   = temp0 + mea0
    IF (lc.gt.1) THEN
        temp_mea0 = temp_mea0 + mea0
    ENDIF
    
    IF (hc.eq.1) THEN 
        temp1 = temp1 + mea0
        IF (lc.gt.1) THEN
            temp_mea1 = temp_mea1 + mea0
        ENDIF    
    ELSEIF (hc.eq.2) THEN 
        temp2 = temp2 + mea0
        IF (lc.gt.1) THEN
            temp_mea2 = temp_mea2 + mea0
        ENDIF        
    ENDIF
    
ENDDO ! sc
ENDDO ! ic
ENDDO ! hc
ENDDO ! ec
ENDDO ! ac
ENDDO ! jc


DO jc = J1,J2-1 ! UP TO J2-1 (69)
DO ac = 1,Na
DO ec = 1,Ne
DO hc = 1,Nh
DO ic = 1,Ni
DO sc = 1,Ns

    lc   = lfun2A_G(jc,ac,ec,hc,ic,sc)
    mea0 = mea2A(jc,ac,ec,hc,ic,sc)
    
    temp0 = temp0 + mea0
    IF (lc.gt.1) THEN
        temp_mea0 = temp_mea0 + mea0
    ENDIF
    
    IF (hc.eq.1) THEN 
        temp1 = temp1 + mea0
        IF (lc.gt.1) THEN
            temp_mea1 = temp_mea1 + mea0
        ENDIF    
    ELSEIF (hc.eq.2) THEN 
        temp2 = temp2 + mea0
        IF (lc.gt.1) THEN
            temp_mea2 = temp_mea2 + mea0
        ENDIF        
    ENDIF
    
        
    lc   = lfun2B_G(jc,ac,ec,hc,ic,sc)
    mea0 = mea2B(jc,ac,ec,hc,ic,sc)
    
    temp0 = temp0 + mea0
    IF (lc.gt.1) THEN
        temp_mea0 = temp_mea0 + mea0
    ENDIF
    
    IF (hc.eq.1) THEN 
        temp1 = temp1 + mea0
        IF (lc.gt.1) THEN
            temp_mea1 = temp_mea1 + mea0
        ENDIF    
    ELSEIF (hc.eq.2) THEN 
        temp2 = temp2 + mea0
        IF (lc.gt.1) THEN
            temp_mea2 = temp_mea2 + mea0
        ENDIF        
    ENDIF
    
ENDDO ! sc
ENDDO ! ic
ENDDO ! hc
ENDDO ! ec
ENDDO ! ac
ENDDO ! jc

temp_p0=temp_mea0/temp0 ! ALL
temp_p1=temp_mea1/temp1 ! GOOD HEALTH
temp_p2=temp_mea2/temp2 ! BAD HEALTH



ind=1 
IF (ind.eq.1) THEN 

	PRINT '(a)','CALIBRATION:'
	PRINT '(a)','                         TARGET RESULT  PARAMETER'
	PRINT '(a,f7.2,f8.4,f12.6)', '[1] YY             & TFP    ', 1.0,YY,TFP
	PRINT '(a,f7.2,f8.4,f12.6)', '[2] K/Y ratio      & beta0  ', KYTarget,KK/YY,beta0
	PRINT '(a,f7.2,f8.4,f12.6)', '[3] avgHour (cond) & cchi   ', HTarget,avgHour,cchi
	PRINT '(a,f7.2,f8.4,f12.6)', '[4] wealth ratio   & phiB1  ', Btarget,aratio75,phiB1
	PRINT '(a,f7.2,f8.4,f12.6)', '[5] part. 60s      & disuP1 ', part60Target,temp_p0,disuP(1)
	PRINT '(a,f7.2,f8.4,f12.6)', '[6] part. 60s G/B  & disuP2 ', part60RTarget,temp_p1/temp_p2,disuP(2)
	PRINT '(a)',' ' 

ENDIF

ENDSUBROUTINE CALIBRATE