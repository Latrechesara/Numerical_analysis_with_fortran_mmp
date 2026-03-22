	dimension x(1:2,0:100), F(1:2,0:100), h(1:2), S(1:2,0:100),
	*J(1:2,1:2,0:100), y(1:2,0:100), JS(1:2)
	real j

*** En-tête du programme:
      write(*,*)'RESOLUTION DES SYSTEMES NON-LINEAIRES' 
	write(*,*)'PAR LA METHODE DU BROYDEN (QUASI-NEWTON)'
	write(*,*)'____________________________________________'

*** Vecteur de départ X(0)
	data (x(i,0),i=1,2)   / 2.0 , 0.0 /
***
	data (J(1,i,0),i=1,2) / 1.0 , 0.0 /
	data (J(2,i,0),i=1,2) / 0.0 , 1.0 /
*** La précision
	eps=1.e-4

************************ Résolution du système**********
************** Pour la 1ère itération: (Newton)*********
	k=0
*** Les équations du système
	F(1,k)=x(1,k)+x(2,k)-3.
	F(2,k)=x(1,k)**2+x(2,k)**2-9.

*** Déterminant de J(0)	
	D=J(1,1,k)*J(2,2,k)-J(2,1,k)*J(1,2,k)

*** On résout le système JH=-F
	h(1)=(F(2,k)*J(1,2,k)-F(1,k)*J(2,2,k))/D
	h(2)=(J(2,1,k)*F(1,k)-J(1,1,k)*F(2,k))/D

*** X=X+h 
	do 2 i=1,2
	x(i,1)=x(i,k)+h(i) 
2	continue

	write(*,201)k,(x(i,1),i=1,2)
********************************************************
	do 1 k=1,100

*** Les équations du système
	F(1,k)=x(1,k)+x(2,k)-3.
	F(2,k)=x(1,k)**2+x(2,k)**2-9.

*** Les vecteur S et Y
	do 3 i=1,2
	Y(i,k-1)=f(i,k)-f(i,k-1)
	S(i,k-1)=x(i,k)-x(i,k-1)
3	continue

*** Calculons S²:
	ss=0
	do 4 i=1,2
	ss=ss+s(i,k-1)*s(i,k-1)
4	continue

*** Le vecteur J*S
	do 5 n=1,2
	JS(n)=0			    
	do 6 m=1,2,1
	JS(n)=JS(n)+J(n,m,k-1)*S(m,k-1)
6	continue
5	continue
*** (Y-J*S)
	do 7 i=1,2
	JS(i)=y(i,k-1)-JS(i)
7	continue
*** Produit Vecteurs Colonne*Ligne (Y-J*S)*tS	
	do 8 n=1,2
	do 9 m=1,2
	J(n,m,k)=JS(n)*S(m,k-1) 
9	continue
8	continue

***Calcule de J(k)=J(k-1)+((Y-J*S)*tS)/S²
	do 10 n=1,2
	do 12 m=1,2
	J(n,m,k)=J(n,m,k)/ss+J(n,m,k-1)
12	continue 
10	continue

*** Déterminant de J	
	D=J(1,1,k)*J(2,2,k)-J(2,1,k)*J(1,2,k)

*** On résout le système JH=-F
	h(1)=(F(2,k)*J(1,2,k)-F(1,k)*J(2,2,k))/D
	h(2)=(J(2,1,k)*F(1,k)-J(1,1,k)*F(2,k))/D

*** X=X+h 
	do 14 i=1,2
	x(i,k+1)=x(i,k)+h(i) 
14	continue

	write(*,201)k,(x(i,k+1),i=1,2)

*** Test de la précision (Critère d'arrêt)
	xx=abs(h(1))
	if(xx.LT.abs(h(2))) xx=abs(h(2))
	if(xx.LE.eps) GOTO 15

1	continue

*** Affichage des résultats:
15	write(*,*)'La solution est:'
	write(*,200)(x(i,k+1), i=1,2) 
      write(*,*)'Le nombre d iterations:',k+1
	write(*,*)'Avec une precision:', eps

200	format(2f20.6)
201   format('|k=', I2  , '---->', 'X=(', 2f12.6, ')')

	end