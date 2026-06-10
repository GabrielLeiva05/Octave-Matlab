% LEIVA, Gabriel Nicolás - Legajo 14642
clc, clear;

function rdo = f(t, z)
  td = 750;

  K = (1/50)*[-2 1 0;
              1 -2 1;
              0 (2/3) (-2/3)];

  p = 6*[1;0;0];

  if (t > td)
    g = 1;
    rdo = K*z+p*g;
  else
    g = t/td;
    rdo = K*z+p*g;
  endif
endfunction

dt = 10;
t = 0:dt:4000;

N = length(t);

z = zeros(3, N);
z(:,1) = [0;0;0];

omega = 0.5;

% Aplicamos Runge Kutta
for i=2:N
  k1 = dt*f(t(i-1),z(:,i-1));
  xg = t(i-1)+dt/(2*omega);
  yg = z(:,i-1)+k1/(2*omega);
  k2 = dt*f(xg,yg);
  z(:,i) = z(:,i-1)+(1-omega)*k1+omega*k2;
endfor

% Graficamos z1, z2 y z3 en función de t
z1 = z(1,:);
z2 = z(2,:);
z3 = z(3,:);

figure(1)
plot(t,z1,t,z2,t,z3);

% Mostramos los resultados de z en t=2000
idx_z = (2000/dt)+1;
disp("El vector z con componentes z1,z2,z3 en t=2000 es: ");
disp(z(:,idx_z));

% Calculamos la primera derivada de z
dz2dt = zeros(1, N);

for i=1:N
  if (i == 1) % Realizamos derivada primera asimetrica hacia adelante
    dz2dt(i) = (1/(2*dt))*(-3*z2(i)+4*z2(i+1)-z2(i+2));
  elseif (i == N) % Realizamos derivada primera asimetrica hacia atras
    dz2dt(i) = (1/(2*dt))*(3*z2(i)-4*z2(i-1)+z2(i-2));
  else  % Realizamos derivada primera central
    dz2dt(i) = (1/(2*dt))*(z2(i+1)-z2(i-1));
  endif
endfor

figure(2)
plot(t, dz2dt);

% Obtenemos el valor maximo de la derivada y el t correspondiente
max_valor = dz2dt(1);
max_idx = 1;

for i=2:N
  if (dz2dt(i)>max_valor)
    max_valor = dz2dt(i);
    max_idx = i;
  endif
endfor

disp("El valor maximo de la derivada es: ");
disp(max_valor);
disp("El tiempo t en el que ocurre se encuentra en t(max_idx) y es: ");
disp(t(max_idx));
