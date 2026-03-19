function main
  % Comandos para limpiar consola
  clc, clear;

  xi = 2.72;
  tolerancia = 10^-3;
  [solucion, iteraciones] = newtonRaphson(xi, tolerancia);

  printf('La solucion es: %f\n',solucion);
  printf('La cantidad de iteraciones es: %d\n', iteraciones);

endfunction

function fx = imagenf(v)
  p = 13.5;
  a = 1.39;
  b = 0.03913;
  R = 0.08206;
  T = 298.15;
  n= 1.5;
  fx = p*v^3 - (p*n*b + n*R*T)*v^2 + n^2*a*v - n^3*a*b;
endfunction

function f2 = imagenf2(v)
  p = 13.5;
  a = 1.39;
  b = 0.03913;
  R = 0.08206;
  T = 298.15;
  n= 1.5;
  f2 = 3 * p * v^2 - (p*n*b + n*R*T)*2*v + n^2*a;
endfunction

function [xi, iter] = newtonRaphson(xi, tolerancia)
  iter = 0;
  while (abs(imagenf(xi)) > tolerancia)
  xi = xi - (imagenf(xi)) / (imagenf2(xi));
  iter++;
  endwhile
endfunction
