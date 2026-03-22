	dimension A(1:3,1:3,0:2), Y(1:3,0:100),R(1:100,1:3), U(1:3,1:3),
	*UtV(1:3,1:3),V(1:3,1:3)
	real R
*** En-tête du programme:
      write(*,*)'DETERMINATION DES VALEURS ET VECTEUR PROPRES D"UNE' 
	write(*,*)'MATRICE CARREE PAR LA METHODE DE PUISSANCE ITEREE'
	write(*,*)'____________________________________________'

*** La matrice A	    
	data (a(1,i,0), i=1,3) /   2.0,  1.0,  1.0 /
	data (a(2,i,0), i=1,3) /   1.0,  2.0,  1.0 /
	data (a(3,i,0), i=1,3) /   1.0,  1.0,  4.0 /

*** Le vecteur y(0)
	data (y(i,0), i=1,3)   /   1.0,  0.0,  0.0 /

	eps=1.e-4

*** Affichage
	write(*,*)'La matrice a diagonaliser'
	do 11 j=1,3
	write(*,203)(A(i,j,0),i=1,3)
11	continue

*** Les valeurs propres *******************************
	do 10 n=0,2

	do 3 k=1,100,1

      DO 1 i=1,3
      y(i,k)=0
	  do 2 j=1,3
        y(i,k)=y(i,k)+A(i,j,n)*y(j,k-1)
2	  continue
1	CONTINUE
	 
	i=1
	if(y(i,k).eq.0)	i=2
	if(y(i,k).eq.0)	i=3
	R(k,n+1)=y(i,k)/y(i,k-1)
	
	if (k.EQ.1) GOTO 3
	dr=R(k,n+1)-R(k-1,n+1)
	if (abs(dr).LE.eps) GOTO 15
	
3	continue

15	write(*,201)n+1
	write(*,200)R(k,n+1)
!	write(*,*)k

	
*** Les vecteurs propres ******************************
      do 4 i=1,3
	U(i,n+1)=y(i,k)/(R(k,n+1)**k)
4	continue

	write(*,202)n+1
	write(*,200)(U(i,n+1),i=1,3)
	write(*,*)'*********************'
*** La matrice A suivante (Cas d'une matrice symetrique seulement)
	if (n.EQ.2) STOP

	V=U
	do 5 i=1,3
	do 6 j=1,3
	UtV(i,j)=U(i,n+1)*V(j,n+1)
6	continue
5	continue

	tVU=0
	do 7 i=1,3
	tVU=tVU+V(i,n+1)*U(i,n+1)
7	continue

	do 8 i=1,3
	do 9 j=1,3
	A(i,j,n+1)=A(i,j,n)-(R(k,n+1)/tVU)*UtV(i,j)
9	continue
8	continue

10	continue


200   format(3f7.2)
201   format('*La valeur propre: l',I1)
202   format('*Le vecteur propre: U',I1)
203	format('||',3f7.2,'|') 

	end