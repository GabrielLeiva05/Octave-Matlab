%EJERCICIO INTEGRADOR 5 practica

clc, clear;

function rdo = f(t, Y, dr)
  z1 = Y(1); % z1 = y;
  z2 = Y(2); % z2 = z1' = y';

  T = 15000/13;
  m = 0.1;
  p=10;
  omega1 = 5;

  rdo = [z2;
         (p/m)*sin(omega1*t)-(4*T/(3*m*(dr^2)))*z1];
endfunction

L = 100;
dr = L/2; % divido en 2 por la cantidad de intervalos

dt = 0.01;
t0 = 0;
tf = 4;

t = t0:dt:tf;

len_t = length(t);

Y = zeros(2,len_t);

Y(:,1) = [0;0];

omega2 = 0.5;

for i=2:len_t
  k1 = dt*f(t(i-1),Y(:,i-1),dr);
  xg = t(i-1)+dt/(2*omega2);
  yg = Y(:,i-1)+k1/(2*omega2);
  k2 = dt*f(xg,yg,dr);
  Y(:,i) = Y(:,i-1)+(1-omega2)*k1+omega2*k2;
endfor

%Grafico de u(L/2,t) en todo t
ul2 = Y(1,:);

figure(1)
plot(t,ul2);

%Grafico de v(L/2,t) como funcion de u(L/2,t)
vl2 = Y(2,:);

figure(2)
plot(ul2,vl2);

%valores de u en ts = 1;
ts = (1/dt)+1;

u = [(4/3)*ul2(ts);
     ul2(ts);
     0];

disp("Los valores de u en ts=1 son: ");
disp(u);

%Evaluamos la integral en ts=1, ahora solo depende de r
r = [0;L/2;L]; %nodos
e = u.*(2*pi*r); %expresion para integrar

I = e(1)+e(end);

for i=2:length(e)-1
  if (mod(i,2)==0)
    I += 4*e(i);
  else
    I += 2*e(i);
  endif
endfor

I *= dt/3;

disp("El valor de la integral es: ");
disp(I);


