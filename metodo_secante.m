function main
  % Comandos para limpiar consola
  clc,clear;

  % Declaro los valores iniciales  para formar puntos (x0 f(x0)) y (x1, f(x1)) y tolerancia
  x0 = -1;
  x1 = 0.5;
  tolerancia = 10^-3;

  % Declaro la pendiente m y r_k+1
  m = (imagen(x1)-imagen(x0)) / (x1-x0);
  r = x1 - (imagen(x1) / m);

  % Declaro el plot para graficar la función
  x = -2:0.1:1;
  y = exp(-x)-x;
  plot(x,y);

  [raiz, iteraciones] = secante(x0,x1,r,m,tolerancia);

  printf('La raíz de la funcion es: %f\n', raiz);
  printf('La cantidad de iteraciones es: %f\n', iteraciones);

end

function fx = imagen(punto)
  fx = exp(-punto)-punto;
end

function [r, iter] = secante(x0,x1,r,m,tolerancia)
  iter = 0;
  while (abs(imagen(r)) > tolerancia)
    m = (imagen(x1)-imagen(x0)) / (x1-x0);
    r = x1 - (imagen(x1) / m);
    x0 = x1;
    x1 = r;
    iter++;
  endwhile
end


