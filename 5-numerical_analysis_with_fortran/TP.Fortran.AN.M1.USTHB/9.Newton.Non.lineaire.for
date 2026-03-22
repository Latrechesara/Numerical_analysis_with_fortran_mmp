	dimension x(1:2,1:100), F(1:2,1:100), h(1:2), 
	*J(1:2,1:2,1:100)

*** En-tête du programme:
      write(*,*)'RESOLUTION DES SYSTEMES NON-LINEAIRES' 
	write(*,*)'PAR LA METHODE DU NEWTON'
	write(*,*)'____________________________________________'

*** Vecteur de départ X(0)
	data (x(i,1),i=1,2) / -1.0 , -1.0 /

*** La précision
	eps=1.e-4

*** Résolution du système
	do 1 k=1,100

	F(1,k)=x(1,k)*(x(2,k)**3)+(x(1,k)**2)*x(2,k)+1.
	F(2,k)=(x(1,k)**2)+(x(2,k)**2)-4.

*** La matrice J	    
	J(1,1,k)=(x(2,k)**3)+2*x(1,k)*x(2,k)
	J(1,2,k)=3*x(1,k)*(x(2,k)**2)+(x(1,k)**2)
	J(2,1,k)=2*x(1,k)
	J(2,2,k)=2*x(2,k)

*** Déterminant de J	
	D=J(1,1,k)*J(2,2,k)-J(2,1,k)*J(1,2,k)

*** On résout le système JH=-F
	h(1)=(F(2,k)*J(1,2,k)-F(1,k)*J(2,2,k))/D
	h(2)=(J(2,1,k)*F(1,k)-J(1,1,k)*F(2,k))/D

*** X=X+h 
	do 2 i=1,2
	x(i,k+1)=x(i,k)+h(i) 
2	continue

	write(*,201)k,(x(i,k+1),i=1,2)
	
*** Test de la précision
	xx=abs(h(1))
	if(xx.LT.abs(h(2))) xx=abs(h(2))

	if(xx.LE.eps) GOTO 3

1	continue

*** Affichage des résultats:
3	write(*,*)'La solution est:'
	write(*,200)(x(i,k+1), i=1,2) 
      write(*,*)'Le nombre d iterations:',k
	write(*,*)'Avec une precision:', eps

200	format(2f20.6)
201   format('|k=', I2  , '---->', 'X=(', 2f12.6, ')')

	end