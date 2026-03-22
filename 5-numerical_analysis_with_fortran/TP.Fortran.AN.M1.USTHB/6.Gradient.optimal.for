	dimension A(1:2,1:2),b(1:2),x(1:2),r(1:2),AX(1:2),Ar(1:2)
	
      write(*,*)'RESOLUTION DES SYSTEMES LINEAIRES AX=b' 
	write(*,*)'PAR LA METHODE DU GRADIENT A PAS OPTIMAL'
	write(*,*)'____________________________________________'

      eps=1.e-3
	k=0

***Les éléments de la matrice A.
	A(1,1)=2.
	A(2,1)=1.
	A(1,2)=1.
	A(2,2)=3.
***Le vecteur du départ X0.
	x(1)=1.
	x(2)=0.5
***Les éléments de la matrice b.
	b(1)=1.
	b(2)=0.

***On détermine la matrice [r(k)]	
**Calcul de AX:
8     DO 2 i=1,2
      AX(i)=0
	do 1 j=1,2
      AX(i)=AX(i)+A(i,j)*x(j)
1	continue
2	CONTINUE

***r= A.X-b:
	DO 9 i=1,2
	r(i)=AX(i)-b(i)
9	CONTINUE
	
***Le calcul de Alpha	
     	rr=0
     	DO 3 i=1,2,1
     	rr=rr+r(i)*r(i)
3	CONTINUE

	DO 5 i=1,2,1
      Ar(i)=0
      do 4 j=1,2
      Ar(i)=Ar(i)+A(i,j)*r(j)
4   	continue
5    	CONTINUE

	rrA=0
     	DO 6 i=1,2
      rrA=rrA+Ar(i)*r(i)
6     CONTINUE

	alpha=rr/rrA

***Calcul de la solution X(k)
	DO 7 i=1,2
	x(i)=x(i)-alpha*r(i)
7	CONTINUE

***Numéro de l'itération
	k=k+1							   

***Test de l'incertitude
      if(sqrt(rr).GT.eps) GOTO 8
      
*** Affichage du système qu'on a résolu:
	write(*,*)'Le systeme lineaire AX=B'
	do 10 i=1,2
      write(*,201)(A(i,j), j=1,2),b(i) 
10	continue

***Affichage du résultats (La solution et le nombre de l'itération)
      write(*,*)'*** Les solutions du systeme sont:'
	write(*,*)'X1=',x(1)
	write(*,*)'X2=',x(2)
	write(*,*)'Avec une precision e=',eps
	write(*,*)'____________________________________________'
	write(*,*)'*** Le nombre d"iterations:'
	write(*,*)'k=',k+1
	write(*,*)'____________________________________________'


200	format (3F12.3)
201   format ('||', 2F7.2, '|', 1F7.2)

***Fin de programme
      STOP
      END