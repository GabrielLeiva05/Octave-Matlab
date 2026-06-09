clc, clear;

function rdo = f(t, Y)

  y = Y(1);
  u = Y(2); % u = y' -> u' = y''

  rdo = [u;
         exp(-t)-4*u-3*y];
endfunction

dt = 0.1;
t = 0:dt:5;

N = length(t);

Y = zeros(2,N);

Y(:,1) = [1;0];

omega = 0.5;

for i=2:N
  k1 = dt * f(t(i-1), Y(:,i-1));
  xg = t(i-1)+dt/(2*omega);
  yg = Y(:,i-1)+k1/(2*omega);
  k2 = dt * f(xg, yg);
  Y(:,i) = Y(:,i-1)+(1-omega)*k1+omega*k2;
endfor

y = Y(1,:);
y_prima = Y(2,:);

plot(t,y,t,y_prima);


