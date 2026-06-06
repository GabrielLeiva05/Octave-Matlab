clc, clear;

function rdo = f(t, v)

  x = v(1);
  y = v(2);

  rdo = [-0.25*x+0.1*y+sin(0.2*t);
          0.4*x-0.35*y];
endfunction

dt = 0.05;
t = 0:dt:50;

N = length(t);

omega = 0.5;

v = zeros(2,N);
v(:,1) = [15;5];

for i=2:N
  k1 = dt*f(t(i-1), v(:, i-1));
  xg = t(i-1)+dt/(2*omega);
  yg = v(:,i-1)+(dt/(2*omega))*k1;
  k2 = dt*f(xg,yg);
  v(:, i) = v(:, i-1) + (1-omega)*k1 + omega*k2;
endfor

x = v(1,:);
y = v(2,:);

%Maximo y
[maxY, idxY] = max(y);

disp("El mayor valor es: ");
disp(maxY);
disp("Se encuentra en el indice del vector y numero: ");
disp(idxY);
disp("Y su valor(instante) correspondiente es t(idxY): ");
disp(t(idxY));

%Derivada numerica
dydt = zeros(1,N);

for i=1:N
  if (i == 1)
    dydt(i) = (1/(2*dt))*(-3*y(i)+4*y(i+1)-y(i+2));
  elseif (i == N)
    dydt(i) = (1/(2*dt))*(3*y(i)-4*y(i-1)+y(i-2));
  else
    dydt(i) = (1/(2*dt))* (y(i+1)-y(i-1));
  endif
endfor

plot(t,x,t,y,t,dydt);

% Integracion numerica
I = dydt(1)+dydt(N);

for i=2:(N-1)
  if (mod(i,2) == 0)
    I += 4*dydt(i);
  else
    I += 2*dydt(i);
  endif
endfor

I *= (dt/3);

disp("La integral es: ");
disp(I);

AY = y(N)-y(1);

error = abs((I-AY)/AY)*100;

disp("El error es: ");
disp(error);
