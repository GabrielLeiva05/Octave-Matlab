function main
  % COmandos para limpiar consola
  clc, clear;

  %Declaro Matrices y Vectores
  D = [50,0,0,0;0,50,0,0;0,0,50,0;0,0,0,50];
  B = [0,-25,0,0;-25,0,-25,0;0,-25,0,-25;0,0,-25,0];

  A = D + B;
  T=-inv(D)*B;

  xv= [0;0;0;0];
  vecb = [10;20;20;10];

  vecc = inv(D)*vecb;

  tolerancia = 10^-3;
  [vecResult, iteraciones] = gaussSeidel(T,D,B,vecc,xv,tolerancia, 4, vecb);

  printf('Las componentes del vector resultado es: %d\n', vecResult);
  printf('La cantidad de iteraciones usadas es: %d\n', iteraciones);
endfunction

function [xn, iter] = gaussSeidel(T,D, B, vecc, xv, tolerancia,n,b)
  xn = zeros(n,1);
  iter = 0


  do
    for i=1:n
      suma1 = 0;
      suma2 = 0;
      for j=1:i-1
        suma1+=T(i,j)*xn(j);
      endfor

      for j=i+1:n
        suma2+=T(i,j)*xv(j);
      endfor
      xn(i) = suma1 + suma2+vecc(i);
    endfor
    diferencia = max(abs(xn-xv));
    xv = xn;
    iter++;
  until diferencia < tolerancia

endfunction
