	dimension A(1:3,1:3),D(1:3,1:3),E(1:3,1:3), F(1:3,1:3), b(1:3),
	*x(1:3,0:100), dx(1:3), DE(1:3,1:3), DEI(1:3,1:3), DEIb(1:3),
	*DEIF(1:3,1:3)

*** En-tête du programme:
      write(*,*)'RESOLUTION DES SYSTEMES LINEAIRES AX=b' 
	write(*,*)'PAR LA METHODE DU GAUSS-SEIDEL'
	write(*,*)'____________________________________________'

*** La matrice A	    
	data (a(1,i), i=1,3) /   2.0,  1.0,  1.0 /
	data (a(2,i), i=1,3) /   1.0,  2.0,  1.0 /
	data (a(3,i), i=1,3) /   1.0,  1.0,  4.0 /

*** La matrice B
	data (b(i),   i=1,3) /   8.0,  9.0, 19.0 /

*** Vecteur de départ X(0)
	data (x(i,0), i=1,3) /   1.0,  0.0,  0.0 /


*** Affichage du système qu'on a résolu:
	write(*,*)'Le systeme lineaire AX=B'
	do 12 i=1,3
      write(*,201)(A(i,j), j=1,3), b(i) 
12	continue

*** La précision
	eps=1.e-4

*** Les matrices E F D
	D=0.
      E=-A
	F=-A

	do 1 i=1,3
	D(i,i)=A(i,i)
	do 2 j=1,3
      if(i.LE.j)E(i,j)=0
2	continue
1     continue

	do 35 i=1,3
 	do 34 j=1,3
	if(i.GE.j)F(i,j)=0
34	continue
35    continue

*** La matrice (D-E)
	DE=D-E

***La matrice (D-E)-1
	DEI=0.
	do 16 i=1,3
	DEI(i,i)=1/DE(i,i)
16	continue
	DEI(2,1)=-DE(2,1)/(DE(1,1)*DE(2,2))
	DEI(3,1)=(-DE(3,2)*DEI(2,1)-DE(3,1)/DE(1,1))/DE(3,3)
	DEI(3,2)=-DE(3,2)/(DE(3,3)*DE(2,2))

*** La matrice (D-E)-1*F
	DEIF=matmul(DEI,F)

*** Le vecteur (D-E)-1*b
      do 18 i=1,3
	  DEIb(i)=0.
	  do 18 j=1,3
	  DEIb(i)=DEIb(i)+DEI(i,j)*b(j)
18	  continue
17	continue

*** Résolution du système
	DO 10 k=1,100	

      do 3 i=1,3
	  x(i,k)=0.
	  do 4 j=1,3
	  x(i,k)=x(i,k)+DEIF(i,j)*x(j,k-1)
4	  continue
3	continue

	do 5 i=1,3
	x(i,k)=x(i,k)+DEIb(i)
5	continue

*** Test de la précision
	do 6 i=1,3
        dx(i)=x(i,k)-x(i,k-1)
6	continue

      xx=maxval(dx)
	if ( abs(xx) .LE. eps ) GOTO 11

10    CONTINUE

*** Affichage des résultats:
11	write(*,*)'la solution est:'
	write(*,200)(x(i,k), i=1,3) 
      write(*,*)'Le nombre d iterations:',k
	write(*,*)'Avec une precision:', eps

!*** Pour afficher toutes les itérations:===========!
!	do 17 i=1,k								      !
!      write(*,200)x(1,i),x(2,i),x(3,i)		      !
!17	continue								      !
!===================================================!


200	format (3F12.5)
201   format ('||', 3F7.2, '|', 1F7.2)


	end