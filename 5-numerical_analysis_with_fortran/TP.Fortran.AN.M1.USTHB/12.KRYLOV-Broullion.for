	dimension A(1:2,1:2,0:1), Y(1:2,0:2),R(1:100,1:2), U(1:2,1:2),
	*UtV(1:2,1:2),V(1:2,1:2)

*** En-tête du programme:
      write(*,*)'DETERMINATION DES VALEURS ET VECTEUR PROPRES D"UNE' 
	write(*,*)'MATRICE CARREE PAR LA METHODE DE KRYLOV'
	write(*,*)'____________________________________________'

*** La matrice A	    
	data (A(1,i,0), i=1,2) /   2.0,  1.0 /
	data (A(2,i,0), i=1,2) /   1.0,  2.0 /

*** Le Vecteur de départ y(0)
	data (y(i,0), i=1,2)   /   1.0,  0.0 /

	eps=1.e-4

*** Affichage
	write(*,*)'La matrice a diagonaliser'
	do 11 j=1,2
	write(*,200)(A(i,j,0),i=1,2)
11	continue 
	write(*,*)'****************************'

*** Les valeurs propres *******************************
	n=0
      DO 1 i=1,2
      y(i,k)=0
	  do 2 j=1,2
        y(i,n)=y(i,n)+A(i,j,n)*y(j,k-1)
2	  continue
1	CONTINUE
	 

	

	


	write(*,*)'La valeur propre', n+1
	write(*,200)R(k,n+1)
	
*** Les vecteurs propres ******************************
 




	write(*,*)'Le vacteur propre associe U',n+1
	write(*,200)(U(i,n+1),i=1,3)
	write(*,*)'**************************************'
*** La matrice A suivante (Cas d'une matrice symetrique seulement)














200   format(3f7.2)

	end