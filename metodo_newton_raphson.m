function main
  % Comandos para limpiar la consola
  clc, clear;

  % Declaro un punto inicial x_i (xi, f(xi)) y tolerancia
  xi = 1.3;
  tolerancia = 10^-2;

  % Declaro

  % Declaro el plot para graficar la funcion
  x = 0:0.1:4;
  y = x.^2-4;
  plot(x,y);

  [raiz, iteraciones] = newton_raphson(xi, tolerancia);
  printf('La raíz de la función es: %f\n', raiz);
  printf('La cantidad de iteraciones es: %d\n', iteraciones);

end

function valor_funcion = imagen(x)
  valor_funcion = x^2-4;
end

function valor_derivada = imagen_derivada(x)
  valor_derivada = 2*x;
end

function [xi, iter] = newton_raphson(xi, tolerancia)
  iter = 0;
  do
    % Calculo xi2
    xi2 = xi - (imagen(xi)/imagen_derivada(xi));

    % Recurrencia
    xi = xi2;
    iter++;
  until abs(imagen(xi2)) < tolerancia;
end
