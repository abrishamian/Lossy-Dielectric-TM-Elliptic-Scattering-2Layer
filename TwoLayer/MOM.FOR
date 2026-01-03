C              .__________________________________________.
C              |           IN THE NAME OF GOD             |
C              |      T.Pakizeh & M.S.Abrishamian         |
C              |   K.N. Toosi University of Technology    |
C              |               Tehran - Iran              |
C              |             P.O.Box 16315-1355           |
C              |      Email: msabrish@eetd.kntu.ac.ir     |
C              |             pakizeh@saba.kntu.ac.ir      |
C              |__________________________________________|
c         **********************************************************
c         *   INTERNAL AND EXTERNAL EM FIELD OF MULTILAYER (2)     *
C         *   DIELECTRIC ELLIPTIC CYLINDER                         *
c         *   METHOD = MOM                                         *
c         *   POLARIZATION = TM                                    *
c         *                   2002-2003                            *
c         **********************************************************
	PROGRAM ELLIP_CYIN_MOM
      IMPLICIT NONE
	INTEGER MAX,NB        ! NB = NUMBER OF BOUNDARY
	PARAMETER(MAX = 5000,NB=2)
	REAL X(MAX),Y(MAX),D,LAMBDA,FR,AN,A(NB),B(NB),PHI0,F,U
	REAL BETA,PI,ER(NB+1),SIGMA(NB+1),W,E0,U1,U2,ET,PHI,BR,RMN
	COMPLEX G(MAX,MAX+1),JC,H,EN(MAX),SUM,C1(NB+1),C2(NB+1),C3
	COMPLEX ERC(NB+1)
	INTEGER NCELL,M,N,IP,I,ID(MAX)
	DATA ER /50.0,20.0,1.0/			  ! RELATIVE PERMITTIVITY
	DATA SIGMA/0.50,0.20,0.0/	      ! CONDUCTIVITY OF DIELECTRIC
C----------------------<< CONSTANTS >>----------------------------------
	JC = (0.0,1.0)						 ! SQRT(-1.0)
	PI = 4.0*ATAN(1.0)					 ! PI=3.1415
	E0 = 8.85D-12						 ! FREE SPACE PERMITTIVITY
	FR = 1.D9							 ! FREQUENCY [Hz]
	W = 2*PI*FR							 ! ANGULAR FREQUENCY
	LAMBDA = 3.E8/FR					 ! WAVELENGTH
	BETA = 2.0*PI/LAMBDA				 ! PHASE CONSTANT
	DO I = 1 , NB+1		
	 ERC(I)=ER(I)-JC*SIGMA(I)/(W*E0)     ! COMPLEX RELATIVE PERMITTIVITY	
	ENDDO
C--------------------------<< ELLIPTIC CYLLINDER PARAMETERS >>-------------------      
      A(2) = LAMBDA/2
	B(2) = LAMBDA/4

	F = SQRT(A(2)**2 - B(2)**2)            !  2*F = CONFOCAL DISTANCE
	U2 = 0.5*LOG((A(2)+B(2))/(A(2)-B(2)))  ! U1=ELLIPTIC BOUNDARY PARAMETER						    
	U1 = U2/2
	A(1) = F*COSH(U1)
	B(1) = F*SINH(U1)
	PHI0 = 30.0				          ! DETERMINE ANGLE OF INCIDENT
	PHI0 = PHI0*PI/180.0
C-----------------------------------------------------------------------
	NCELL = 0
	AN = 0.05*LAMBDA/CSQRT(ERC(1))
	D = AN*SQRT(PI)
	CALL ELLIPTIC(NB,MAX,A,B,D,X,Y,NCELL,ID)
	PRINT*,' NCELL=',NCELL
C-----------------------------------------------------------------------
	U = BETA*AN
	DO I = 1 , NB+1
	 C1(I) = 1. + 0.5*(ERC(I)-1.)*(JC*PI*U*H(1,U)+2.)
	 C2(I) = JC*PI*U*0.5*(ERC(I)-1)*REAL(H(1,U))
	ENDDO	
	DO M = 1 , NCELL
	 G(M,NCELL+1)=CEXP(JC*BETA*(X(M)*COS(PHI0)+Y(M)*SIN(PHI0)))
	 DO N = 1 , NCELL
	  IF(M.EQ.N)THEN
	   G(N,N) = C1(ID(N))
	  ELSE
	   RMN = SQRT( (X(M)-X(N))**2 + (Y(M)-Y(N))**2 )
	   BR = BETA*RMN
	   G(M,N) = C2(ID(N))*H(0,BR)
	  ENDIF
	 
	 ENDDO
	ENDDO
C-----------------------------------------------------------------------
	PRINT*,' MATRIX COMPUTATION IS IN PROGRESS'
       CALL CHOLESKY(G,MAX,MAX,NCELL,NCELL+1,EN)
	PRINT*,' MATRIX COMPUTATION IS COMPLETED'
C-----------------------------------------------------------------------
	OPEN(1,FILE='s2.p')
	DO IP = 0 , 360  , 5
	 PHI = PI*IP/180
	 SUM = (0.0,0.0)
	 DO I = 1 , NCELL
	  C3 = EXP(JC*BETA*(X(I)*COS(PHI)+Y(I)*SIN(PHI)))
	  SUM = SUM + ( ERC(ID(I))-1)*EN(I)*U*REAL(H(1,U))*C3
	 ENDDO
	 WRITE(*,41)REAL(IP),PI*CABS(SUM)**2/2
	 WRITE(1,41)REAL(IP),PI*CABS(SUM)**2/2
	ENDDO
	CLOSE(1)
C-----------------------------------------------------------------------
	OPEN(2,FILE='sx.p')
	OPEN(3,FILE='sy.p')
	DO I = 1 , NCELL
	 ET = CABS(EN(I))
	 IF(Y(I).EQ.0.0)THEN
	  WRITE(2,41) X(I)*100 , ET
	  PRINT41, X(I)*100 , ET
	 ENDIF
	 IF(X(I).EQ.0.0)THEN
	  WRITE(3,41) Y(I)*100 , ET
	  WRITE(*,41) Y(I)*100 , ET
	 ENDIF
	ENDDO
	CLOSE(2)
	CLOSE(3)
 41   FORMAT(1X,2F15.4)
	STOP
	END
C***********************************************************************
	SUBROUTINE ELLIPTIC(NB,MAX,A,B,D,X,Y,L,ID)
	IMPLICIT NONE
	INTEGER NB,MAX
	REAL A(NB),B(NB),X(MAX),Y(MAX),U,V,D,EU1,EU2
	INTEGER MAX1,MAX2,L,IX,IY,ID(MAX),I,J
	MAX1 = A(NB)/D+1
	MAX2 = B(NB)/D+1
	DO IX = -MAX1 , MAX1
	 DO IY =  -MAX2 , MAX2
	  U = D*IX
	  V = D*IY	
	  IF( (U/A(NB))**2+(V/B(NB))**2.LE.1.0)THEN
	   L = L + 1
	   X(L) = U
	   Y(L) = V
	  ENDIF
	 ENDDO
	ENDDO
	
	DO I = 1 , L
	 DO J = 2 , NB
	  EU1 = ( X(I)/A(J-1) )**2 + ( Y(I)/B(J-1) )**2
	  EU2 = ( X(I)/A(J) )**2 + ( Y(I)/B(J) )**2
  	  IF( EU1.LT.1.0)THEN
	   ID(I) = J-1
        ELSEIF( EU1.GT.1.0.AND.EU2.LT.1 )THEN
	   ID(I) = J
	  ELSEIF( EU2.GT.1.0 )THEN	
	   ID(I) = J+1
	  ENDIF
	 ENDDO
	ENDDO

	OPEN(1,FILE='S.P')
	DO I = 1 , L
	 IF(I.EQ.1)THEN
	  WRITE(1,41)ID(I),100*X(I),100*Y(I),0.0
	 ELSEIF(I.EQ.L)THEN
	  WRITE(1,49)ID(I),100*X(I),100*Y(I),0.0
	 ELSE
	  WRITE(1,47)ID(I),100*X(I),100*Y(I),0.0
	 ENDIF
	ENDDO

 41     FORMAT(1X,'{Text[FontForm["',I4,'",{"Helvetica-Bold",18}],',
     & '{',F8.4,',',F8.4,',',F8.4,'}','],')
 47     FORMAT(1X,'Text[FontForm["',I4,'",{"Helvetica-Bold",18}],',
     & '{',F8.4,',',F8.4,',',F8.4,'}','],') 
 49     FORMAT(1X,'Text[FontForm["',I4,'",{"Helvetica-Bold",18}],',
     & '{',F8.4,',',F8.4,',',F8.4,'}',']}')

	RETURN
	END
C***********************************************************************
	COMPLEX FUNCTION H(N,X)
	IMPLICIT  NONE
	REAL X,T,Y,SIG,BN,BK,BKP1,BKP2,TINY,JN,J1,J0
	REAL Y0,YN,YK,YKM1,YKM2,C(5),PI,GAMMA
	INTEGER M,MM,IU,N,K
	DATA C/17.1032, 0.2639, 0.6487, -0.0018, 0.6457/
	PI = ACOS(-1.D0)
	IU = ABS(X)
	M = INT( C(1)+C(2)*IU+C(3)*IU+C(4)*IU+C(5)*MAX(N,IU) )
	M = 4*INT(M/4)
	MM = M
	TINY = 3.D-35
	K = MM
	BKP1 = 0.0
	BK = TINY*M
	T = 2.D0*BK
	Y = 2.D0*BK/K
	SIG = 1.D0
	DO K = MM-1,0,-1
	 BKP2 = BKP1
	 BKP1 = BK
	 BK = 2*(K+1)*BKP1/X - BKP2 + TINY*M
	 IF(K.EQ.N) BN = BK
	 IF(K.GT.0.AND.MOD(K,2).EQ.0)THEN
	  T = T + 2*BK
	  SIG = -SIG
	  Y = Y + SIG*2.D0*BK/K
	 ENDIF
	 IF(K.EQ.0)T = T + BK
	ENDDO
	GAMMA = 0.57721566490153286D0
	Y = 2.D0/PI*( LOG(X/2.) + GAMMA )*BK - 4.D0/PI*Y
	JN = BN/T
	J0 = BK/T
	J1 = BKP1/T
	Y0 = Y/T
	IF(N.GT.0)THEN
	 YKM1 = Y0
	 YK = (J1*Y0 - 2.D0/(PI*X))/J0
	 DO K = 2 , N
	  YKM2 = YKM1
	  YKM1 = YK
	  YK = 2.D0*(K-1)*YKM1/X - YKM2
	 ENDDO
	 YN = YK
	ELSE
	 YN = Y0
	ENDIF
	H = CMPLX(JN ,-YN)
	RETURN
	END
C***********************************************************************
	SUBROUTINE CHOLESKY(A,MAX,MAX1,N,M,X)
	COMPLEX A(MAX,MAX1),X(MAX),SUM
	DO J = 2 , M
	 A(1,J) = A(1,J)/A(1,1)
	ENDDO
	DO I = 2 , N
	 DO II = I , N
	  SUM = (0.0,0.0)
	  DO K = 1 , I-1
	   SUM = SUM + A(II,K)*A(K,I)
	  ENDDO
	  A(II,I) = A(II,I) - SUM
	 ENDDO
	 DO J = I+1, M
	  SUM = (0.0,0.0)
	  DO K = 1 , I-1
	   SUM = SUM + A(I,K)*A(K,J)
	  ENDDO
	  A(I,J) = (A(I,J) - SUM)/A(I,I)
	 ENDDO
	ENDDO
	X(N) = A(N,M)
	DO NN = 1 , N-1
	 SUM = (0.0,0.0)
	 I = N - NN
	 DO J = I+1 , N
	  SUM = SUM + A(I,J)*X(J)
	 ENDDO
	 X(I) = A(I,M) - SUM
	ENDDO
	RETURN
	END
C***********************************************************************