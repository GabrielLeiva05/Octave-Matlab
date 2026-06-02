clc, clear;

function r = R(t)
  r = [5*exp(t)+8*exp(2*t)+cos(t);
      -8*exp(2*t)+4*exp(t);
      -cos(t)-3*sin(t)+exp(t)];
endfunction

dt = 0.0005;

M = [1 0 0
    0 -1 0
    0 0 2];

C = [4 0 0
    0 -1 0
    0 0 3];

K = [0 4 1
    4 2 0
    1 0 1];

u0 = [1;2;1];

ud0 = [1;4;0];

G = inverse(M + (dt/2)*C);

D = G*(2*M-dt^2*K);

H = G*((dt/2)*C -M);

udd0 = inverse(M)*(R(0)-C*ud0-K*u0);

u_ant = u0 - dt* ud0 +((dt^2)/2)*udd0;

t = 0:dt:3;
N = length(t);

u = zeros(3, N);
u(:,1) = u0;

for i=2:N
  b = (dt^2)*G*R(t(i));
  u(:,i)= b + D*u(:,i-1)+H*u_ant;
  u_ant = u(:,i-1);
endfor

plot(t,u(1,:),";u1;");
hold on;

plot(t,u(2,:),";u2;");

plot(t,u(3,:),";u3;");
