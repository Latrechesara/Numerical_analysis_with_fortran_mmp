	dimension A(1:3,1:3), b(1:3), R(1:3,1:3), RT(1:3,1:3),
	*Y(1:3),X(1:3)
*** En-tête du programme:
      write(*,*)'RESOLUTION DES SYSTEMES LINEAIRES AX=b' 
	write(*,*)'PAR LA METHODE DU CHOLESKI'
	write(*,*)'____________________________________________'

*** La matrice A	    
	data (a(1,i), i=1,3) /   1.0,  2.0,  3.0 /
	data (a(2,i), i=1,3) /   2.0,  5.0, -4.0 /
	data (a(3,i), i=1,3) /  -3.0, -4.0, 14.0 /
*** La matrice B
	data (b(i), i=1,3)   /  -1.0, -3.0,  1.0 /

*** Les éléments de la matrice R
	R=0.
	R(1,1)=sqrt(a(1,1))
	R(2,1)=a(2,1)/R(1,1)
	R(3,1)=a(3,1)/R(1,1)
	R(2,2)=sqrt(a(2,2)-(R(2,1)**2))
	R(3,2)=(a(3,2)-R(3,1)*R(2,1))/R(2,2)
	R(3,3)=sqrt(a(3,3)-(R(3,2)**2)-(R(3,1)**2))

*** Matrice transposé de R
	do 1 i=1,3
	do 2 j=1,3
	RT(i,j)=R(j,i)
2	continue
1	continue
*** Le système RY=B
	y(1)=b(1)/R(1,1)
	y(2)=(b(2)-R(2,1)*y(1))/R(2,2)
	y(3)=(b(3)-R(3,1)*y(1)-R(3,2)*y(2))/R(3,3)	
*** Le système RT*X=Y	
	x(3)=y(3)/RT(3,3)
	x(2)=(y(2)-RT(2,3)*x(3))/RT(2,2)
	x(1)=(y(1)-RT(1,2)*x(2)-RT(1,3)*x(3))/RT(1,1)

*** Affichage du système qu'on a résolu:
	write(*,*)'Le systeme lineaire AX=B a resoudre:'
	do 7 i=1,3
      write(*,201)(A(i,j), j=1,3),b(i) 
7	continue

*** La solution est le vecteur b(3):
	write(*,*)'Les solutions du systeme sont:'
	write(*,200)x


*** Format (Réel et 3 chiffres aprés la virgule)
200	format (3F12.3)
201   format ('||', 3F7.2, '|', 1F7.2)


	end