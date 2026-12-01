      PROGRAM solidSolidC
C -------------------------------------------------------------------- C 
C Computes complex reflection and transmission coefficients for solid- C
C solid interface.                                                     C
C -------------------------------------------------------------------- C 
C
      INTEGER   i
      REAL*4    alpha1, beta1, rho1, alpha2, beta2, rho2, p
      COMPLEX   etaa1, etaa2, etab1, etab2, a(4,4)
      COMPLEX   det, C11, C12, C13, C14, rPP, rPS, tPP, tPS
      COMPLEX   rPPe, rPSe, tPPe, tPSe
C
      DATA alpha1/6.8/, beta1/3.9/, rho1/2.8/, alpha2/8.0/, 
     &     beta2/4.6/, rho2/3.3/
C
C Loop over incidence angle
C
      DO i = 0,90
C
         p=sin(i*3.1416/180.)/alpha1
         etaa1=sqrt(CMPLX(1./alpha1/alpha1-p*p))
         etaa2=sqrt(CMPLX(1./alpha2/alpha2-p*p))
         etab1=sqrt(CMPLX(1./beta1/beta1-p*p))
         etab2=sqrt(CMPLX(1./beta2/beta2-p*p))
C
C Defines matrix
C
         a(1,1)=-p
         a(1,2)=-etab1
         a(1,3)=p
         a(1,4)=-etab2
         a(2,1)=etaa1
         a(2,2)=-p
         a(2,3)=etaa2
         a(2,4)=p
         a(3,1)=-rho1*(1.-2.*beta1*beta1*p*p)
         a(3,2)=2.*rho1*beta1*beta1*p*etab1
         a(3,3)=rho2*(1.-2.*beta2*beta2*p*p)
         a(3,4)=2.*rho2*beta2*beta2*p*etab2
         a(4,1)=2.*rho1*beta1*beta1*p*etaa1
         a(4,2)=rho1*(1.-2.*beta1*beta1*p*p)
         a(4,3)=2.*rho2*beta2*beta2*p*etaa2
         a(4,4)=-rho2*(1.-2.*beta2*beta2*p*p)
C
C Computes determinant
C
      C11=a(2,2)*a(3,3)*a(4,4)+a(3,2)*a(4,3)*a(2,4)+a(2,3)*a(3,4)*a(4,2)
     &   -a(4,2)*a(3,3)*a(2,4)-a(4,3)*a(3,4)*a(2,2)-a(3,2)*a(2,3)*a(4,4)
      C12=a(2,1)*a(3,3)*a(4,4)+a(3,1)*a(4,3)*a(2,4)+a(2,3)*a(3,4)*a(4,1)
     &   -a(4,1)*a(3,3)*a(2,4)-a(4,3)*a(3,4)*a(2,1)-a(3,1)*a(2,3)*a(4,4)
      C13=a(2,1)*a(3,2)*a(4,4)+a(3,1)*a(4,2)*a(2,4)+a(2,2)*a(3,4)*a(4,1)
     &   -a(4,1)*a(3,2)*a(2,4)-a(4,2)*a(3,4)*a(2,1)-a(3,1)*a(2,2)*a(4,4)
      C14=a(2,1)*a(3,2)*a(4,3)+a(3,1)*a(4,2)*a(2,3)+a(2,2)*a(3,3)*a(4,1)
     &   -a(4,1)*a(3,2)*a(2,3)-a(4,2)*a(3,3)*a(2,1)-a(3,1)*a(2,2)*a(4,3)
C
         det=a(1,1)*C11-a(1,2)*C12+a(1,3)*C13-a(1,4)*C14
C
C PP reflection
C
         a(1,1)=p
         a(1,2)=-etab1
         a(1,3)=p
         a(1,4)=-etab2
         a(2,1)=etaa1
         a(2,2)=-p
         a(2,3)=etaa2
         a(2,4)=p
         a(3,1)=rho1*(1.-2.*beta1*beta1*p*p)
         a(3,2)=2.*rho1*beta1*beta1*p*etab1
         a(3,3)=rho2*(1.-2.*beta2*beta2*p*p)
         a(3,4)=2.*rho2*beta2*beta2*p*etab2
         a(4,1)=2.*rho1*beta1*beta1*p*etaa1
         a(4,2)=rho1*(1.-2.*beta1*beta1*p*p)
         a(4,3)=2.*rho2*beta2*beta2*p*etaa2
         a(4,4)=-rho2*(1.-2.*beta2*beta2*p*p)
C
C Computes determinant
C
      C11=a(2,2)*a(3,3)*a(4,4)+a(3,2)*a(4,3)*a(2,4)+a(2,3)*a(3,4)*a(4,2)
     &   -a(4,2)*a(3,3)*a(2,4)-a(4,3)*a(3,4)*a(2,2)-a(3,2)*a(2,3)*a(4,4)
      C12=a(2,1)*a(3,3)*a(4,4)+a(3,1)*a(4,3)*a(2,4)+a(2,3)*a(3,4)*a(4,1)
     &   -a(4,1)*a(3,3)*a(2,4)-a(4,3)*a(3,4)*a(2,1)-a(3,1)*a(2,3)*a(4,4)
      C13=a(2,1)*a(3,2)*a(4,4)+a(3,1)*a(4,2)*a(2,4)+a(2,2)*a(3,4)*a(4,1)
     &   -a(4,1)*a(3,2)*a(2,4)-a(4,2)*a(3,4)*a(2,1)-a(3,1)*a(2,2)*a(4,4)
      C14=a(2,1)*a(3,2)*a(4,3)+a(3,1)*a(4,2)*a(2,3)+a(2,2)*a(3,3)*a(4,1)
     &   -a(4,1)*a(3,2)*a(2,3)-a(4,2)*a(3,3)*a(2,1)-a(3,1)*a(2,2)*a(4,3)
C
         rPP=a(1,1)*C11-a(1,2)*C12+a(1,3)*C13-a(1,4)*C14
         rPPe=(rPP/det)*(rPP/det)
C
C PS reflection
C
         a(1,1)=-p
         a(1,2)=p
         a(1,3)=p
         a(1,4)=-etab2
         a(2,1)=etaa1
         a(2,2)=etaa1
         a(2,3)=etaa2
         a(2,4)=p
         a(3,1)=-rho1*(1.-2.*beta1*beta1*p*p)
         a(3,2)=rho1*(1.-2.*beta1*beta1*p*p)
         a(3,3)=rho2*(1.-2.*beta2*beta2*p*p)
         a(3,4)=2.*rho2*beta2*beta2*p*etab2
         a(4,1)=2.*rho1*beta1*beta1*p*etaa1
         a(4,2)=2.*rho1*beta1*beta1*p*etaa1
         a(4,3)=2.*rho2*beta2*beta2*p*etaa2
         a(4,4)=-rho2*(1.-2.*beta2*beta2*p*p)
C
C Computes determinant
C
      C11=a(2,2)*a(3,3)*a(4,4)+a(3,2)*a(4,3)*a(2,4)+a(2,3)*a(3,4)*a(4,2)
     &   -a(4,2)*a(3,3)*a(2,4)-a(4,3)*a(3,4)*a(2,2)-a(3,2)*a(2,3)*a(4,4)
      C12=a(2,1)*a(3,3)*a(4,4)+a(3,1)*a(4,3)*a(2,4)+a(2,3)*a(3,4)*a(4,1)
     &   -a(4,1)*a(3,3)*a(2,4)-a(4,3)*a(3,4)*a(2,1)-a(3,1)*a(2,3)*a(4,4)
      C13=a(2,1)*a(3,2)*a(4,4)+a(3,1)*a(4,2)*a(2,4)+a(2,2)*a(3,4)*a(4,1)
     &   -a(4,1)*a(3,2)*a(2,4)-a(4,2)*a(3,4)*a(2,1)-a(3,1)*a(2,2)*a(4,4)
      C14=a(2,1)*a(3,2)*a(4,3)+a(3,1)*a(4,2)*a(2,3)+a(2,2)*a(3,3)*a(4,1)
     &   -a(4,1)*a(3,2)*a(2,3)-a(4,2)*a(3,3)*a(2,1)-a(3,1)*a(2,2)*a(4,3)
C
         rPS=a(1,1)*C11-a(1,2)*C12+a(1,3)*C13-a(1,4)*C14
         rPSe=(rPS/det)*(rPS/det)*(etab1/etaa1)
C
C PP transmission
C
         a(1,1)=-p
         a(1,2)=-etab1
         a(1,3)=p
         a(1,4)=-etab2
         a(2,1)=etaa1
         a(2,2)=-p
         a(2,3)=etaa1
         a(2,4)=p
         a(3,1)=-rho1*(1.-2.*beta1*beta1*p*p)
         a(3,2)=2.*rho1*beta1*beta1*p*etab1
         a(3,3)=rho1*(1.-2.*beta1*beta1*p*p)
         a(3,4)=2.*rho2*beta2*beta2*p*etab2
         a(4,1)=2.*rho1*beta1*beta1*p*etaa1
         a(4,2)=rho1*(1.-2.*beta1*beta1*p*p)
         a(4,3)=2.*rho1*beta1*beta1*p*etaa1
         a(4,4)=-rho2*(1.-2.*beta2*beta2*p*p)
C
C Computes determinant
C
      C11=a(2,2)*a(3,3)*a(4,4)+a(3,2)*a(4,3)*a(2,4)+a(2,3)*a(3,4)*a(4,2)
     &   -a(4,2)*a(3,3)*a(2,4)-a(4,3)*a(3,4)*a(2,2)-a(3,2)*a(2,3)*a(4,4)
      C12=a(2,1)*a(3,3)*a(4,4)+a(3,1)*a(4,3)*a(2,4)+a(2,3)*a(3,4)*a(4,1)
     &   -a(4,1)*a(3,3)*a(2,4)-a(4,3)*a(3,4)*a(2,1)-a(3,1)*a(2,3)*a(4,4)
      C13=a(2,1)*a(3,2)*a(4,4)+a(3,1)*a(4,2)*a(2,4)+a(2,2)*a(3,4)*a(4,1)
     &   -a(4,1)*a(3,2)*a(2,4)-a(4,2)*a(3,4)*a(2,1)-a(3,1)*a(2,2)*a(4,4)
      C14=a(2,1)*a(3,2)*a(4,3)+a(3,1)*a(4,2)*a(2,3)+a(2,2)*a(3,3)*a(4,1)
     &   -a(4,1)*a(3,2)*a(2,3)-a(4,2)*a(3,3)*a(2,1)-a(3,1)*a(2,2)*a(4,3)
C
         tPP=a(1,1)*C11-a(1,2)*C12+a(1,3)*C13-a(1,4)*C14
         IF (AIMAG(tPPe).EQ.0.) THEN
            tPPe=(tPP/det)*(tPP/det)*(etaa2*rho2/etaa1/rho1)
         END IF
C
C PS transmission
C
         a(1,1)=-p
         a(1,2)=-etab1
         a(1,3)=p
         a(1,4)=p
         a(2,1)=etaa1
         a(2,2)=-p
         a(2,3)=etaa2
         a(2,4)=etaa1
         a(3,1)=-rho1*(1.-2.*beta1*beta1*p*p)
         a(3,2)=2.*rho1*beta1*beta1*p*etab1
         a(3,3)=rho2*(1.-2.*beta2*beta2*p*p)
         a(3,4)=rho1*(1.-2.*beta1*beta1*p*p)
         a(4,1)=2.*rho1*beta1*beta1*p*etaa1
         a(4,2)=rho1*(1.-2.*beta1*beta1*p*p)
         a(4,3)=2.*rho2*beta2*beta2*p*etaa2
         a(4,4)=2.*rho1*beta1*beta1*p*etaa1
C
C Computes determinant
C
      C11=a(2,2)*a(3,3)*a(4,4)+a(3,2)*a(4,3)*a(2,4)+a(2,3)*a(3,4)*a(4,2)
     &   -a(4,2)*a(3,3)*a(2,4)-a(4,3)*a(3,4)*a(2,2)-a(3,2)*a(2,3)*a(4,4)
      C12=a(2,1)*a(3,3)*a(4,4)+a(3,1)*a(4,3)*a(2,4)+a(2,3)*a(3,4)*a(4,1)
     &   -a(4,1)*a(3,3)*a(2,4)-a(4,3)*a(3,4)*a(2,1)-a(3,1)*a(2,3)*a(4,4)
      C13=a(2,1)*a(3,2)*a(4,4)+a(3,1)*a(4,2)*a(2,4)+a(2,2)*a(3,4)*a(4,1)
     &   -a(4,1)*a(3,2)*a(2,4)-a(4,2)*a(3,4)*a(2,1)-a(3,1)*a(2,2)*a(4,4)
      C14=a(2,1)*a(3,2)*a(4,3)+a(3,1)*a(4,2)*a(2,3)+a(2,2)*a(3,3)*a(4,1)
     &   -a(4,1)*a(3,2)*a(2,3)-a(4,2)*a(3,3)*a(2,1)-a(3,1)*a(2,2)*a(4,3)
C
         tPS=a(1,1)*C11-a(1,2)*C12+a(1,3)*C13-a(1,4)*C14
         tPSe=(tPS/det)*(tPS/det)*(etab2*rho2/etaa1/rho1)
C
         WRITE(6,*) i, abs(rPPe), abs(rPSe), abs(tPPe), abs(tPSe)
C
      END DO
C
      END
