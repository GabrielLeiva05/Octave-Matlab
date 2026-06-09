clc, clear;

function rdo = f(t, Y)

  M = [2 0;
       0 1];

  C = [0.4 -0.1;
       -0.1 0.3];

  K = [6 -2;
       -2 4];

  R = [10*sin(2*t);
       5*cos(t)];

  u = Y(1:2);
  du = Y(3:4);

  inv_M = inv(M);

  rdo = [du;
         inv_M*(R-C*du-K*u)];
endfunction

dt = 0.05;
t = 0:dt:4;

N = length(t);

Y = zeros(4,N);

Y(:,1) = [0.5;
          -0.2;
          1;
          0.5];

omega = 0.5;

for i=2:N
  k1 = dt *f(t(i-1),Y(:,i-1));
  xg = t(i-1)+dt/(2*omega);
  yg = Y(:,i-1)+k1/(2*omega);
  k2 = dt * f(xg,yg);
  Y(:,i) = Y(:, i-1)+(1-omega)*k1+omega*k2;
endfor

u1 = Y(1:2,:);
u2 = Y(3:4, :);

figure(1);
plot(t,u1,t,u2);
