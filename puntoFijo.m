function main
  % Comandos para limpiar consola
  clc, clear;

  % Vector y función para el plot
  x = 1:0.1:4;
  y = x.^2-3;
  plot(x,y);

  % Valores
  xk = 1.6;
  tolerancia = 10^-3;

  % Llamado a puntoFijo
  [raiz, iteraciones] = puntoFijo(xk, tolerancia);

  % Imprimo Vals
  printf('La raíz de la función dada es: %f\n', raiz);
  printf('La cantidad de iteraciones es: %d\n', iteraciones);

end

function gx = imageng(val)
  gx = (-1/3) * val^2 + val + 1;
endfunction

function [xk, iter] = puntoFijo(xk, tolerancia)
  iter = 0;
  while (abs(xk - imageng(xk)) > tolerancia)
  xk = imageng(xk);
  iter++;
  endwhile
endfunction
