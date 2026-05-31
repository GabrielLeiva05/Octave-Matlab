clc, clear;

h1 = 0.1;

x1 = 0:h1:0.4;
fx1 = [1,7,4,3,5];

h2 = 0.2;

x2 = 0:h2:0.4;
fx2 = [1,4,5];

long_fx1 = length(fx1);
long_fx2 = length(fx2);

I1 = fx1(1)+fx1(long_fx1);
I2 = fx2(1)+fx2(long_fx2);

suma_interior1 = 0;
suma_interior2 = 0;

for i=2:long_fx1-1
  suma_interior1 += 2*fx1(i);
endfor

for i =2:long_fx2-1
  suma_interior2 += 2*fx2(i);
endfor

I1 += suma_interior1;
I1 = (h2/2)*I1;
I2 += suma_interior2;
I2= (h2/2)*I2;

disp(I1);
disp(I2);
plot(x1,fx1, x2, fx2);
