function main
  %Comandos para limpiar consola
  clc, clear;

  %Declaro valores
  A = [-10,4;-4,0];
  x0 = [-3;2];
  tolerancia = 10^-4;

  [lambda, xnuevo, iteraciones] = metodoPotencia(A, x0, tolerancia);

  printf('El valor lambda es: %f\n', lambda);
  printf('El autovector es: \n');
  disp (xnuevo);
  printf('La cantidad de iteraciones es: %d\n', iteraciones);
endfunction

function [lambda, xnuevo, iter] = metodoPotencia(A, x0, tolerancia)
  iter = 0;
  lambda = 0;
  lambda_nuevo = 0;
  xnuevo = x0 / norm(x0, inf);

  do
    lambda = lambda_nuevo;
    xnuevo = A*xnuevo;
    lambda_nuevo = (xnuevo' * (A * xnuevo)) / (xnuevo' * xnuevo);
    xnuevo = xnuevo / norm(xnuevo, inf);
    iter++;
  until abs(lambda - lambda_nuevo) < tolerancia
  lambda = lambda_nuevo;
endfunction


