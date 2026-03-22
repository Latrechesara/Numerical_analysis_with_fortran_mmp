	dimension x(1:3,0:100), dx(1:3)

*** Vecteur de départ X(0)
	data (x(i,0),i=1,3) / 1.0 , 0.0 , 1.0 /

*** La précision
	eps=1.e-4


*** Résolution du système
	do 1 k=1,100
	x(1,k)=(-19.-x(2,k-1))/19.
	x(2,k)=-(26.+8*x(1,k-1))/2.
	x(3,k)=-20.-6*x(1,k-1)-2*x(2,k-1)

	write(*,200)(x(i,k),i=1,3)
*** Test de la précision
	do 2 i=1,3
	dx(i)=x(i,k)-x(i,k-1)
2	continue
	
      xx=maxval(dx)
	if(abs(xx).LE.eps) GOTO 3

1	continue


*** Affichage des résultats:
3	write(*,*)'la solution est:'
	write(*,200)(x(i,k), i=1,3) 
      write(*,*)'Le nombre d"iterations:',k
	write(*,*)'Avec une precision:', eps


200	format(3f12.6)
	end