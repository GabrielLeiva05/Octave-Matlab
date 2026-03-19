function main
  clc, clear;

  % Variables de intervalo [1,4] y r_k+1
  a = 1;
  b = 4;
  r = (a + b) / 2;

  tolerancia = 10^-3; % Tolerancia para condicion de parada

  % Dibujo el resultado mediante un plot
  x = 1:0.1:4;
  y = x.^2 - 9;
  plot(x,y);

  [raiz, iteraciones] = biseccion(a,b,r,tolerancia);

  printf('La raíz de la función es : %f\n', raiz);
  printf('La cantidad de iteraciones con bisección es: %f\n', iteraciones);
end

function fx = imagen(extremo)
  fx = extremo^2 - 9;
end

function [r, iter] = biseccion(a,b,r, tolerancia)
  iter = 0;
  if (imagen(a) * imagen(b) < 0)
    while (abs(imagen(r)) > tolerancia)
      if (imagen(a) * imagen(r) < 0)
        b = r;
      else
        a = r;
      endif
      r = (a + b) / 2;
      iter++;
    endwhile
  endif
end

