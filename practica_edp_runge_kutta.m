clc, clear;

function dy = f(A,y)
  dy = A*y;
endfunction

dt = 0.0005;

t = 0:dt:10;
N = length(t);

M = [0.25^2 0 0;
     0 0.50^2 0;
     0 0 0.75^2];

K = (12/0.25^2)*[
      2 -1 0;
     -1 2 -1;
      0 -1 2];

u0 = [sin(pi*0.25);
      sin(pi*0.50);
      sin(pi*0.75)];

ud0 = [3;3;3];

A = [zeros(3,3) eye(3);
     -inv(M)*K zeros(3,3)];

y = zeros(6,N);

y(:,1) = [u0;
          ud0];

for i=2:N

  k1 = f(A,y(:,i-1));

  k2 = f(A,y(:,i-1)+(dt/2)*k1);

  k3 = f(A,y(:,i-1)+(dt/2)*k2);

  k4 = f(A,y(:,i-1)+dt*k3);

  y(:,i) = y(:,i-1) + (dt/6)*(k1+2*k2+2*k3+k4);

endfor

plot(t,y(1,:),
     t,y(2,:),
     t,y(3,:))

legend("U1","U2","U3")
grid on
