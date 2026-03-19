function main
  % Comandos para limpiar la consola
  clc, clear;

  % Declaro variables del intervalo [1,4]  tolerancia
  a = 0;
  b = 1;
  tolerancia = 10^-3;

  % Declaro pendiente m y r_k+1
  m = (imagen(b) - imagen(a))/(b - a);
  r = b - (imagen(b)/m);

  % Realizo el plot de la función
  x = -2:0.1:1;
  y = exp(-x)-x;
  plot(x,y);

  [raiz, iteraciones] = regula_falsi(a,b,r,m,tolerancia);

  printf('La raíz de la funcion es: %f\n', raiz);
  printf('La cantidad de iteraciones fue de: %f\n', iteraciones);
end

function fx = imagen(extremo)
  fx = exp(-extremo)-extremo;
end

function [r, iter] = regula_falsi(a,b,r,m,tolerancia)
  iter = 0;
  if ((imagen(a) * imagen(b)) < 0)
    while (abs(imagen(r)) > tolerancia )
      if ((imagen(a) * imagen(r)) < 0)
        b = r;
      else
        a = r;
      endif
      m = (imagen(b) - imagen(a))/(b - a);
      r = b - imagen(b) / m;
      iter++;
    endwhile
  endif
end


