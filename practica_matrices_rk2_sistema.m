clc, clear;

function rdo = f(t, v)

  M = [1 0; 0 2];

  C = [0.5 0; 0 0.3];

  K = [4 -1; -1 2];

  F = [sin(t); cos(t)];

  inv_M = inv(M);

  y = v(1:2);
  z = v(3:4);

  rdo = [z;
         inv_M*(F-C*z-K*y)];

endfunction

dt = 0.5;
t = 0:dt:20;

N = length(t);

v = zeros(4, N);

v(:,1) = [0;1;2;0];

omega = 0.5;

for i=2:N
  k1 = dt * f(t(i-1), v(:,i-1));
  xg = t(i-1) + dt/(2*omega);
  yg = v(:, i-1)+k1/(2*omega);
  k2 = dt * f(xg,yg);
  v(:, i) = v(:,i-1)+(1-omega)*k1+omega*k2;
endfor

y = v(1:2,:);
dy = v(3:4,:);
figure(1)
plot(t, y);

%Maximo primer grado de libertad
y1 = v(1,:);
[maxY1, idxY1] = max(y1);

disp("El valor maximo de y1 es: ");
disp(maxY1);
disp("El instante de tiempo es: ");
disp(t(idxY1));

%Derivada de y1
dy1 = zeros(1, N);

for i=1:N
  if (i==1)
    dy1(i) = (1/(2*dt))*(-3*y1(i)+4*y1(i+1)-y1(i+2));
  elseif (i == N)
    dy1(i) = (1/(2*dt))*(3*y1(i)-4*y1(i-1)+y1(i-2));
  else
    dy1(i) = (1/(2*dt))*(y1(i+1)-y1(i-1));
  endif
endfor

figure(2)
plot(t,dy1);

%Integracion de y1
I = y1(1)+y1(N);

for i=2:(N-1)
  if (mod(i,2) == 0)
    I += 4*dy1(i);
  else
    I += 2*dy1(i);
  endif
endfor

I *= (dt/3);

disp("La integral es: ");
disp(I);

%calculo error
AT = y1(N)-y1(1);
error = abs((I-AT)/AT)*100;

disp("El error es: ");
disp(error);
