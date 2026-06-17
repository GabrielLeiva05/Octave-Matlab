%PRACTICA FINAL - M5

clc, clear;

function rdo = g(t)
  td = 50;

  if (t>td)
    rdo = 0;
  else
    rdo = (-4*(t^2-t*td))/(td^2);
  endif
endfunction

M = [5 0 0 0 0;
     0 5 0 0 0;
     0 0 5 0 0;
     0 0 0 5 0;
     0 0 0 0 5];

K = [2 -1 0 0 0;
     -1 2 -1 0 0;
     0 -1 2 -1 0;
     0 0 -1 2 -1;
     0 0 0 -1 2];

b = (50/18)*[5;8;9;8;5];

tf = 150;
dt = 1/10;

t = 0:dt:tf;

N = length(t);

u0 = [0;0;0;0;0];
%ud0 = [0;0;0;0;0];
%Calculo la segunda derivada y u_ant
inv_M = inv(M);

udd0 = inv_M*(b*g(t(1))-K*u0);

u_ant = u0 + ((dt^2)/2)*udd0;

%Calculamos G, D y H

G = inv(M);

D = G*(2*M-(dt^2)*K);

H = G*(-M);

%Preparamos el bucle

u_sig = zeros(5,N);

u_sig(:,1)=u0;

for i=2:N
  f = (dt^2)*G*(b*g(t(i-1)));
  u_sig(:,i)= f+D*u_sig(:,i-1)+H*u_ant;
  u_ant = u_sig(:,i-1);
endfor

u3 = u_sig(3,:);

figure(1)
plot(t,u3);

%Para la solucion discreta: sol = (tk/dt)+1;

sol = (50/dt)+1;
disp(u_sig(:,sol));
