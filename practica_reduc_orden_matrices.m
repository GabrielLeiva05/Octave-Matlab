clc, clear;

function rdo = f(t, Y)

  M = [1 0;
       0 2];

  C = [0.5 0;
       0 0.3];

  K = [4 -1;
       -1 2];

  F = [sin(t);cos(t)];

  y = Y(1:2);
  u = Y(3:4); %u=y'

  inv_M = inv(M);

  rdo = [u;
        inv_M*(F-C*u-K*y)];
endfunction

dt = 0.1;
t = 0:dt:5;

N = length(t);

Y = zeros(4,N);

Y(:,1) = [0;
          0;
          1;
          0];

omega = 0.5;

for i=2:N
  k1 = dt * f(t(i-1), Y(:,i-1));
  xg = t(i-1) + dt/(2*omega);
  yg = Y(:, i-1)+k1/(2*omega);
  k2 = dt * f(xg,yg);
  Y(:, i) = Y(:,i-1) + (1-omega)*k1+omega*k2;
endfor

y = Y(1:2,:);
y_prima = Y(3:4,:);

plot(t,y,t,y_prima);

