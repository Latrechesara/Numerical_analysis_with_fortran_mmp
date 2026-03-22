	dimension A(1:3,1:3,0:3), P(1:3,1:3,1:3),b(1:3,0:3),x(1:3)
	dimension T(1:3,1:3),R(1:3,1:3),V(1:3,1:3),P1(1:3,1:3),  
     *P2(1:3,1:3),P3(1:3,1:3)

*** En-tête du programme:
      write(*,*)'RESOLUTION DES SYSTEMES LINEAIRES AX=b' 
	write(*,*)'PAR LA METHODE DU GAUSS'
	write(*,*)'____________________________________________'

*** La matrice A	    
	data (a(1,i,0), i=1,3) /   1.0,  0.0, -1.0 /
	data (a(2,i,0), i=1,3) /   5.0,  6.0,  0.0 /
	data (a(3,i,0), i=1,3) /   2.0,  7.0,  3.0 /
*** La matrice B
	data (b(i,0), i=1,3)   /  -6.0, 27.0, 29.0 /

!=========================RESOLUTION===========================
	P=0.
	do 3 k=1,3
*** Rendre la matrice P(k) une matrice unitaire I:
	do 1 i=1,3
	P(i,i,k) = 1.0
1	continue

*** Calculons les éléments de la matrice P(k):
	do 2 i=1,3 
	P(i,k,k)=-a(i,k,k-1)/a(k,k,k-1)
	if(i.LT.k) P(i,k,k)=0  
2	continue
	P(k,k,k)=1/a(k,k,k-1)
	
*** Calculons la matrice A(k): (Produit matrice*matrice)	
	DO 6 j=1,3	 
        DO 5 i=1,3 
	  A(i,j,k)=0
          do 4 l=1,3,1
 	    A(i,j,k)=A(i,j,k)+P(i,l,k)*A(l,j,k-1)
4	    continue
5	  CONTINUE
6    	CONTINUE

*** Calculons la matrice b(k): (Produit matrice*vecteur)
      DO 8 i=1,3
      b(i,k)=0.
	  do 7 j=1,3
        b(i,k)=b(i,k)+p(i,j,k)*b(j,k-1)
7	  continue
8	CONTINUE

3	continue

!======================= RESULTATS =============================

*** Affichage du système qu'on a résolu:
	write(*,*)'Le systeme lineaire AX=B'
	do 9 i=1,3,1
      write(*,201)(A(i,j,0), j=1,3),b(i,0) 
9	continue

*** La solution est le vecteur A(3)X=b(3):
	x(3)=b(3,3)
	x(2)=b(2,3)-a(2,3,3)*x(3)
	x(1)=b(1,3)-a(1,2,3)*x(2)-a(1,3,3)*x(3)

      write(*,*)'Les solutions du systeme sont:'
	write(*,200)x

*** On peut maintenant calculer l'inverse de la matrice A:
**On sait que A-1=U-1*L-1,
*Calculons L-1 (ou T): L-1=P(3)P(2)P(1)      
	do 11 i=1,3
	do 10 j=1,3
	P1(i,j)=P(i,j,1)
	P2(i,j)=P(i,j,2)
      P3(i,j)=P(i,j,3)
10	continue
11	continue

	T=matmul(P3,P2)
	T=matmul(T,P1)

*Calculons U-1 (ou V):
      V=0.
  	do 12 i=1,3
 	V(i,i) = 1.0
12	continue
	V(1,2)=-a(1,2,3)
	V(1,3)=a(1,2,3)*a(2,3,3)-a(1,3,3)
	V(2,3)=-a(2,3,3)

*Calculons A-1:
	R=matmul(V,T)

 	write(*,*)'L inverse de la matrice A'
	do 13 i=1,3
      write(*,201)(R(i,j), j=1,3)
13	continue
      
!Remarque =============================================!
!  On peut afficher les matrice P(k) et A(k) aussi car ! 
!   ils sont toujours stockées dans la dimension 'k'.  !
!======================================================!

*** Format (Réel et 3 chiffres aprés la virgule)
200	format (3F12.3)
201   format ('||', 3F7.2, '|', 1F7.2)

	
	end