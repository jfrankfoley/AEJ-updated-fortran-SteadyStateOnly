MODULE NUMERICAL_LIBRARIES
  IMPLICIT NONE
CONTAINS

  ! ==========================================================
  ! Function: DNORDF(x)
  ! Purpose:  Approximate standard normal CDF F(x)
  ! ==========================================================
  DOUBLE PRECISION FUNCTION DNORDF(x)
    IMPLICIT NONE
    DOUBLE PRECISION, INTENT(IN) :: x
    ! Abramowitz & Stegun approximation
    DOUBLE PRECISION :: t, b1, b2, b3, b4, b5, p

    p = 0.2316419D0
    b1 = 0.319381530D0
    b2 = -0.356563782D0
    b3 = 1.781477937D0
    b4 = -1.821255978D0
    b5 = 1.330274429D0

    t = 1.0D0/(1.0D0 + p*ABS(x))
    DNORDF = 1.0D0 - (1.0D0/SQRT(2.0D0*3.141592653589793D0))*EXP(-0.5D0*x*x)* &
              (b1*t + b2*t**2 + b3*t**3 + b4*t**4 + b5*t**5)

    IF (x < 0.0D0) DNORDF = 1.0D0 - DNORDF
  END FUNCTION DNORDF

END MODULE NUMERICAL_LIBRARIES
