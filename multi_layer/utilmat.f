c
c aniosotropic reflectivity package from Vera Schulte-Pelkum in March 2005
c based on code by Peter Shearer and various others, see individual READMEs 
c and source code comments for details and description
c  
c minor modifications by Thorsten Becker
c
c
c
cc ZERO66 fills a 6x6 matrix with zeros
      SUBROUTINE ZERO66(c)
      implicit double precision (a-h,o-z)
      dimension c(6,6)
      do 20 i=1,6
      do 10 j=1,6
      c(i,j)=0.0d0
10    continue
20    continue
      return
      end
c
c
c DISP66 displays a 6x6 matrix
      SUBROUTINE DISP66(c)
      implicit double precision (a-h,o-z)
      dimension c(6,6)
      DO j=1,6
         print 20,c(j,1),c(j,2),c(j,3),c(j,4),c(j,5),c(j,6)
      END DO
20    format (6f10.4)
      return
      end
c
c
c DISP33 displays a 3x3 matrix
      SUBROUTINE DISP33(c)
      implicit double precision (a-h,o-z)
      dimension c(3,3)
      DO j=1,3
         print 20,c(j,1),c(j,2),c(j,3)
      END DO
20    format (3f10.4)
      return
      end
c
c
c subroutine MMULT multiplies two square matrices
      SUBROUTINE MMULT(a,b,c,n)
      implicit double precision (a-h,o-z)
      dimension a(n,n),b(n,n),c(n,n)
      do 40 i=1,n
      do 30 j=1,n
         c(i,j)=0.0d0
         DO k=1,n
            c(i,j)=c(i,j)+a(i,k)*b(k,j)
         END DO
30    continue
40    continue
      return
      end
c
c
c
c
      SUBROUTINE INVERT(A, N, DETERM)
C$$$$$ CALLS NO OTHER ROUTINES
C  MODIFIED VERSION OF UCSD MATINV,  TO INVERT SQUARE MATRIX  A  IN PLACE.
C  THE ARRAY  A  MUST BE N BY N CLOSE PACKED, WITH N.LE.30,  DETERMINANT
C  APPEARS IN  DETERM. SINGULAR MATRICES ARE DETECTED BY ZERO DETERMINANT
      implicit double precision (a-h,o-z)
      DIMENSION A(N,N),IPIVOT(30),INDEX(30,2),PIVOT(30)
      EQUIVALENCE(IROW,JROW),(ICOLUM,JCOLUM),(AMAX,T,SWAP)
      DETERM=1.0d0
      DO J=1,N
      IPIVOT(J)=0.0d0
      END DO
      DO I=1,N
      AMAX=0.0d0
      DO 105 J=1,N
      IF ((IPIVOT(J)-1).NE.0) GO TO 60
      GO TO 105
   60 DO 100 K=1,N
      IF ((IPIVOT(K)-1).LT.0) GO TO 80
      IF ((IPIVOT(K)-1).EQ.0) GO TO 100
      GO TO 740
   80 IF ((ABS(AMAX)-ABS(A(J,K))).LT.0) GO TO 85
      GO TO 83
 83   IF (.NOT.(AMAX.EQ.0.0d0 .AND. A(J,K).EQ.0.0d0)) GO TO 100
   85 IROW=J
      ICOLUM=K
      AMAX=A(J,K)
  100 CONTINUE
  105 CONTINUE
      IPIVOT(ICOLUM)=IPIVOT(ICOLUM)+1
      IF ((IROW-ICOLUM).NE.0) GO TO 140
      GO TO 260
  140 DETERM=-DETERM
      DO L=1,N
      SWAP=A(IROW,L)
      A(IROW,L)=A(ICOLUM,L)
      A(ICOLUM,L)=SWAP
      END DO
  260 INDEX(I,1)=IROW
      INDEX(I,2)=ICOLUM
      PIVOT(I)=A(ICOLUM,ICOLUM)
      DETERM=DETERM*PIVOT(I)
      IF (DETERM.EQ.0.0d0) RETURN
      A(ICOLUM,ICOLUM)=1.0d0
      DO L=1,N
      A(ICOLUM,L)=A(ICOLUM,L)/PIVOT(I)
      END DO
      DO L1=1,N
      IF ((L1-ICOLUM).NE.0) GO TO 400
      GO TO 550
  400 T=A(L1,ICOLUM)
      A(L1,ICOLUM)=0.0d0
      DO L=1,N
      A(L1,L)=A(L1,L)-A(ICOLUM,L)*T
      END DO
  550 CONTINUE
      END DO
      END DO
      DO 710 I=1,N
      L=N+1-I
      IF ((INDEX(L,1)-INDEX(L,2)).NE.0) GO TO 630
      GO TO 710
  630 JROW=INDEX(L,1)
      JCOLUM=INDEX(L,2)
      DO 705 K=1,N
      SWAP=A(K,JROW)
      A(K,JROW)=A(K,JCOLUM)
      A(K,JCOLUM)=SWAP
  705 CONTINUE
  710 CONTINUE
  740 RETURN
      END                                                                !INVERT
