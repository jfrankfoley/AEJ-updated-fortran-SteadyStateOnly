SUBROUTINE ALLOCATION
 
USE PARAMS
USE GLOBALS
USE FUNCTIONS
USE NUMERICAL_LIBRARIES   

IMPLICIT NONE


ALLOCATE(cfun1_G(1:J1-1,Na,Ne,Nh,Ni,Ns))     
ALLOCATE(cfun2A_G(J1:J2-1,Na,Ne,Nh,Ni,Ns))
ALLOCATE(cfun2B_G(J1:J2-1,Na,Ne,Nh,Ni,Ns))
ALLOCATE(cfun3_G(J2:Nj,Na,Nh,Ns))


ALLOCATE(lfun1_G(1:J1-1,Na,Ne,Nh,Ni,Ns)) 
ALLOCATE(lfun2A_G(J1:J2-1,Na,Ne,Nh,Ni,Ns))
ALLOCATE(lfun2B_G(J1:J2-1,Na,Ne,Nh,Ni,Ns))


ALLOCATE(bfun2B_G(J1:J2-1,Na,Ne,Nh,Ni,Ns))


ALLOCATE(cfun1_L(1:J1-1,Na,Ne,Nh,Ni,Ns))
ALLOCATE(cfun2A_L(J1:J2-1,Na,Ne,Nh,Ni,Ns))
ALLOCATE(cfun2B_L(J1:J2-1,Na,Ne,Nh,Ni,Ns))
ALLOCATE(cfun3_L(J2:Nj,Na,Nh,Ns)) 

 
ALLOCATE(lfun1_L(1:J1-1,Na,Ne,Nh,Ni,Ns)) 
ALLOCATE(lfun2A_L(J1:J2-1,Na,Ne,Nh,Ni,Ns))
ALLOCATE(lfun2B_L(J1:J2-1,Na,Ne,Nh,Ni,Ns))


ALLOCATE(vfun1(1:J1-1,Na,Ne,Nh,Ni,Ns)) 
ALLOCATE(vfun2A(J1:J2-1,Na,Ne,Nh,Ni,Ns))
ALLOCATE(vfun2B(J1:J2-1,Na,Ne,Nh,Ni,Ns))
ALLOCATE(vfun3(J2:Nj,Na,Nh,Ns)) 


ALLOCATE(ssfun2A(J1:J2-1,Na,Ne,Nh,Ni,Ns))
ALLOCATE(ssfun2B(J1:J2-1,Na,Ne,Nh,Ni,Ns))
ALLOCATE(ssfun3(J2:Nj,Na,Nh,Ns)) 


ALLOCATE(sstaxfun1(1:J1-1,Na,Ne,Nh,Ni,Ns)) 
ALLOCATE(sstaxfun2A(J1:J2-1,Na,Ne,Nh,Ni,Ns))
ALLOCATE(sstaxfun2B(J1:J2-1,Na,Ne,Nh,Ni,Ns)) 


ALLOCATE(ytaxfun1(1:J1-1,Na,Ne,Nh,Ni,Ns)) 
ALLOCATE(ytaxfun2A(J1:J2-1,Na,Ne,Nh,Ni,Ns))
ALLOCATE(ytaxfun2B(J1:J2-1,Na,Ne,Nh,Ni,Ns)) 
ALLOCATE(ytaxfun3(J2:Nj,Na,Nh,Ns)) 


ALLOCATE(lincfun1(1:J1-1,Na,Ne,Nh,Ni,Ns)) 
ALLOCATE(lincfun2A(J1:J2-1,Na,Ne,Nh,Ni,Ns)) 
ALLOCATE(lincfun2B(J1:J2-1,Na,Ne,Nh,Ni,Ns))


ALLOCATE(kfun1(1:J1-1,Na,Ne,Nh,Ni,Ns)) 
ALLOCATE(kfun2A(J1:J2-1,Na,Ne,Nh,Ni,Ns))
ALLOCATE(kfun2B(J1:J2-1,Na,Ne,Nh,Ni,Ns))
ALLOCATE(kfun3(J2:Nj,Na,Nh,Ns)) 


ALLOCATE(kincfun1(1:J1-1,Na,Ne,Nh,Ni,Ns))
ALLOCATE(kincfun2A(J1:J2-1,Na,Ne,Nh,Ni,Ns)) 
ALLOCATE(kincfun2B(J1:J2-1,Na,Ne,Nh,Ni,Ns)) 
ALLOCATE(kincfun3(J2:Nj,Na,Nh,Ns)) 


ALLOCATE(lefun1(1:J1-1,Na,Ne,Nh,Ni,Ns))
ALLOCATE(lefun2A(J1:J2-1,Na,Ne,Nh,Ni,Ns))  
ALLOCATE(lefun2B(J1:J2-1,Na,Ne,Nh,Ni,Ns))


ALLOCATE(beqfun1(1:J1-1,Na,Ne,Nh,Ni,Ns))
ALLOCATE(beqfun2A(J1:J2-1,Na,Ne,Nh,Ni,Ns)) 
ALLOCATE(beqfun2B(J1:J2-1,Na,Ne,Nh,Ni,Ns)) 
ALLOCATE(beqfun3(J2:Nj,Na,Nh,Ns)) 


ALLOCATE(ETpenfun2A(J1:J2-1,Na,Ne,Nh,Ni,Ns)) 
ALLOCATE(ETpenfun2B(J1:J2-1,Na,Ne,Nh,Ni,Ns))  


ALLOCATE(trfun1(1:J1-1,Na,Ne,Nh,Ni,Ns)) 
ALLOCATE(trfun2A(J1:J2-1,Na,Ne,Nh,Ni,Ns))  
ALLOCATE(trfun2B(J1:J2-1,Na,Ne,Nh,Ni,Ns))  
ALLOCATE(trfun3(J2:Nj,Na,Nh,Ns)) 


ALLOCATE(mea1(1:J1-1,Na,Ne,Nh,Ni,Ns))  
ALLOCATE(mea2A(J1:J2-1,Na,Ne,Nh,Ni,Ns))   
ALLOCATE(mea2B(J1:J2-1,Na,Ne,Nh,Ni,Ns))  
ALLOCATE(mea3(J2:Nj,Na,Nh,Ns)) 


ALLOCATE(ssadj(J1:J2))
		

ENDSUBROUTINE ALLOCATION
 