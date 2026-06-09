clc, clear;

function rdo = f(t, y)

  T = y(1);
  C = y(2);

  rdo = [-0.12*T+0.8*C+15+2*sin(0.1*t);
          -0.05*C-0.01*T+1];
endfunction

dt = 0.2;
t = 0:dt:100;

N = length(t);

omega = 0.5;
y = zeros(2, N);

y(:, 1) = [25;8];

for i=2:N
  k1 = dt*f(t(i-1), y(:, i-1));
  xg = t(i-1) + dt/(2*omega);
  yg = y(:, i-1) + k1/(2*omega);
  k2 = dt*f(xg,yg);
  y(:,i) = y(:,i-1) + (1-omega)*k1+ omega*k2;
endfor

T = y(1, :);
C = y(2, :);

plot(t, T, t, C);

% derivada numerica

dTdt = zeros(1,N);

for i=1:N
  if (i == 1)
    dTdt(i)=(1/(2*dt)) *(-3*T(i)+4*T(i+1)-T(i+2));
  elseif (i == N)
    dTdt(i) =(1/(2*dt)) * (3*T(i)-4*T(i-1)+T(i-2));
  else
    dTdt(i) = (1/(2*dt)) * (T(i+1)-T(i-1));
  endif
endfor

% maximo valor dTdt
max_DT = dTdt(1);
max_i = 1;

for i=1:N
  if (dTdt(i)> max_DT)
    max_DT = dTdt(i);
    max_i = i;
  endif
endfor

disp(max_DT);
disp(t(max_i));

% integral simpson compuesta
dTdt = dTdt .^2;
I = dTdt(N) + dTdt(1);

for i=2:(N-1)
  if (mod(i,2) == 0)
    I += 4*dTdt(i);
  else
    I += 2*dTdt(i);
  endif
endfor

I *= (dt/3);

disp(I);

% error

AT = T(N)-T(1);
error = abs((I-AT)/AT)*100;

disp(error);

