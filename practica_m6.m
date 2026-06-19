%MODELO PRACTICA FINAL - M6

clc, clear;

L = 100;
T = 10000;
m = 0.8;

h = L/6; %Porque hay 7 puntos -> 6 intervalos.

r = 0:h:L;

%Ya conocemos u(L) = 0 -> nos quedan el resto de incógnitas.

K = [-3 4 -1 0 0 0;
     -18 72 -54 0 0 0;
     0 -27 72 -45 0 0;
     0 0 -30 72 -42 0;
     0 0 0 -31.5 72 -40.5;
     0 0 0 0 -32.4 72];

M = [0 0 0 0 0 0;
     0 0.8 0 0 0 0;
     0 0 0.8 0 0 0;
     0 0 0 0.8 0 0;
     0 0 0 0 0.8 0;
     0 0 0 0 0 0.8];

disp("La matriz K es: ");
disp(K);
disp("La matriz M es: ");
disp(M);

%Buscamos el menor autovalor resolviendo el sistema
%lambda = w^2 -> sqrt(min(lambda))

x0 = ones(6,1);
tolerancia = 0.0001;
error = 1;

while error>tolerancia
  avec = K \ (M*x0);  %AUTOVECTOR
  avec_norm = avec / norm(avec, inf); %AUTOVECTOR NORMALIZADO
  lambda = 1 ./ (avec ./ x0); %VALORES LAMBDA
  error = norm(avec_norm-x0, inf);  %ERROR
  x0 = avec_norm; %ACTUALIZAMOS X0
end

disp("El valor menor de lambda=w^2 es: ");
disp(min(lambda));
disp("El autovector normalizado asociado al sistema es: ");
disp(avec_norm);

%Calculo la derivada del autovector
len_avec = length(avec_norm);
avec_der = zeros(len_avec,1);

for i=1:len_avec
  if (i == 1)
    avec_der(i)=(1/(2*h))*(-3*avec_norm(i)+4*avec_norm(i+1)-avec_norm(i+2));
  elseif (i == len_avec)
    avec_der(i)=(1/(2*h))*(3*avec_norm(i)-4*avec_norm(i-1)+avec_norm(i-2));
  else
    avec_der(i)=(1/(2*h))*(avec_norm(i+1)-avec_norm(i-1));
  endif
endfor

disp("El vector de derivadas es: ");
disp(avec_der);
