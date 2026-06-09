clc, clear;

function rdo = R(t)

  rdo = [sin(t);
         cos(t)];
endfunction

M = [1 0;
     0 2];

C = [0.5 0;
     0 0.3];

K = [4 -1;
     -1 2];

dt = 0.1;

t = 0:dt:5;

N = length(t);

u0 = [0;0];

ud0 = [1;0];

Rt = R(t(1));

inv_M = inv(M);

udd0 = inv_M*(Rt-C*ud0-K*u0);

u_ant = u0 + dt*ud0 + (dt/2) * udd0;

G = inv(M +(dt/2)*C);

D = G*(M-(dt^2)*K);

H = inv_M*((dt/2)*K - M);

u_sig = zeros(2,N);

u_sig(:,1) = u0;

for i=2:N
  b = (dt^2)*G*R(t(i-1));
  u_sig(:,i) = b+D*u_sig(:,i-1)+u_ant;
  u_ant = u_sig(:,i-1);
endfor

u1 = u_sig(1,:);
u2 = u_sig(2,:);

plot(t,u1,t,u2);

