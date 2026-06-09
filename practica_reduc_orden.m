clc, clear;

function rdo = f(t, v)

  y = v(1);
  u = v(2); %u=y'

  rdo = [u;
         t-3*u-2*y];
endfunction

dt = 0.1;
t = 0:dt:5;

N = length(t);

v = zeros(2, N);

v(:,1) = [1;0];

omega = 0.5;

for i=2:N
  k1 = dt * f(t(i-1), v(:,i-1));
  tg = t(i-1)+dt/(2*omega);
  yg = v(:,i-1) + k1/(2*omega);
  k2 = dt * f(tg, yg);
  v(:,i) = v(:,i-1)+(1-omega)*k1+omega*k2;
endfor

y = v(1,:);
y_prima = v(2,:);

plot(t,y,t,y_prima);

