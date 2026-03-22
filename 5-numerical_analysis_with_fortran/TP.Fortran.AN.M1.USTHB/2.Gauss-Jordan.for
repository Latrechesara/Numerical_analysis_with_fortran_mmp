	dimension A(1:3,1:3,0:3), P(1:3,1:3,1:3),b(1:3,0:3),
	*V(1:3,1:3), P1(1:3,1:3), P2(1:3,1:3), P3(1:3,1:3)
*** En-tête du programme:
      write(*,*)'RESOLUTION DES SYSTEMES LINEAIRES AX=b' 
	write(*,*)'PAR LA METHODE DU GAUSS-JORDAN'
	write(*,*)'____________________________________________'

*** La matrice A	    
	data (a(1,i,0), i=1,3) /   4.0,  25.0, 10.0 /
	data (a(2,i,0), i=1,3) /   8.0,  -1.0,  3.0 /
	data (a(3,i,0), i=1,3) /  12.0,   5.0,  7.0 /
*** La matrice B
	data (b(i,0), i=1,3)   /  -6.0, 27.0,  29.0 /

	P=0
	do 3 k=1,3
*** Rendre la matrice P(k) une matrice unitaire I:
	do 1 i=1,3
	P(i,i,k) = 1.0
1	continue

*** Calculons les éléments de la matrice P(k):
	do 2 i=1,3
	P(i,k,k)=-a(i,k,k-1)/a(k,k,k-1)
2	continue
	P(k,k,k)=1/a(k,k,k-1)

Calculons la matrice A(k): (Produit matrice*matrice)	
	DO 6 j=1,3	 
        DO 5 i=1,3 
	  A(i,j,k)=0
          do 4 l=1,3,1
 	    A(i,j,k)=A(i,j,k)+P(i,l,k)*A(l,j,k-1)
4	    continue
5	  CONTINUE
6    	CONTINUE
Calculons la matrice b(k): (Produit matrice*vecteur)
      DO 13 i=1,3
      b(i,k)=0
	  do 12 j=1,3
        b(i,k)=b(i,k)+p(i,j,k)*b(j,k-1)
12	  continue
13	CONTINUE

3	continue

*** Affichage du système qu'on a résolu:
	write(*,*)'Le systeme lineaire AX=B'
	do 7 i=1,3
      write(*,201)(A(i,j,0), j=1,3),b(i,0) 
7	continue

*** La solution est le vecteur b(3):
	write(*,*)'Les solutions du systeme sont:'
	write(*,*)'x1=',b(1,3)
	write(*,*)'x2=',b(2,3)
	write(*,*)'x3=',b(3,3)

*** L'inverse de la matrice A (Produit de 3 matrices)
	do 8 i=1,3
	do 9 j=1,3
	P1(i,j)=P(i,j,1)
	P2(i,j)=P(i,j,2)
	P3(i,j)=P(i,j,3)
9	continue
8	continue
	
	V=matmul(P3,P2)
	V=matmul(V,P1)

	write(*,*)'L inverse de la matrice A'
	do 10 i=1,3
      write(*,201)(V(i,j), j=1,3)
10	continue


!Remarque =============================================!
! On peut afficher les matrice P(k) et A(k) aussi car  !
! ils sont toujours stockées dans la dimension 'k'.	 !
!======================================================!

*** Format (Réel et 3 chiffres aprés la virgule)

201   format ('||', 3F7.2, '|', 1F7.2)

	
	end
