function main
  %Comandos para limpiar consola
  clc, clear;

  %Declaro valores
  A = [-10,4;-4,0];
  Ainv = inv(A);
  x0 = [-3;2];
  tolerancia = 10^-4;

  [lambda, xnuevo, iteraciones] = metodoPotenciaInversa(Ainv, x0, tolerancia);

  printf('El valor lambda es: %f\n', lambda);
  printf('El autovector es: \n');
  disp (xnuevo);
  printf('La cantidad de iteraciones es: %d\n', iteraciones);
endfunction

function [lambda, xnuevo, iter] = metodoPotenciaInversa(Ainv, vecInic, tolerancia)
  iter = 0;
  lambda = 0;
  lambda_nuevo = 0;
  xnuevo = vecInic / norm(vecInic, inf);

  do
    lambda = lambda_nuevo;
    xnuevo = Ainv*xnuevo;
    lambda_nuevo = (xnuevo' * (Ainv*xnuevo)) / (xnuevo' * xnuevo);
    lambda_nuevo = 1/lambda_nuevo;
    xnuevo = xnuevo / norm(xnuevo, inf);
    iter++;
  until abs(lambda - lambda_nuevo) < tolerancia
  lambda = lambda_nuevo;
endfunction

