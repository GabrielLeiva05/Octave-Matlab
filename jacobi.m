function main
  % COmandos para limpiar consola
  clc, clear;

  %Declaro Matrices y Vectores
  D = [50,0,0,0;0,50,0,0;0,0,50,0;0,0,0,50];
  B = [0,-25,0,0;-25,0,-25,0;0,-25,0,-25;0,0,-25,0];

  A = D + B;

  xv= [0;0;0;0];
  vecb = [10;20;20;10];

  vecc = inv(D)*vecb;

  tolerancia = 10^-3;
  [vecResult, iteraciones] = jacobi(D,B,vecc,xv,tolerancia);

  printf('Las componentes del vector resultado es: %d\n', vecResult);
  printf('La cantidad de iteraciones usadas es: %d\n', iteraciones);
endfunction

function [xn, iter] = jacobi(D, B, vecc, xv, tolerancia)
  iter = 0;
  do
    xn = -(inv(D))*B*xv + vecc;
    diferencia = max(abs(xn-xv));
    xv = xn;
    iter++;
  until diferencia < tolerancia

endfunction
