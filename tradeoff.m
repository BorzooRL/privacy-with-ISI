sinc = @(x) (x==0) + (x~=0).*sin(pi*(x+eps))./(pi*(x+eps));
qfunc = @(x) 1/2*erfc(x/sqrt(2));
t_0 = 0.4;
SNR = 10;
ee = qfunc(sqrt(SNR)*(1-2*sinc(t_0)))/qfunc(sqrt(SNR));
perr = 1/(1+exp(ee));

N = 1000; %range of left and right bits having ISI
M = 20000; %sample data points
histbin = 1000; %histogram bins
p = [0:0.1:1];

epsilon = zeros(size(p));
zeta1 = epsilon;
zeta2 = epsilon;

g = sqrt(SNR)*sinc([-N:-1 1:N]'+t_0);






for i = 1 : length(p) 
r = rand(M,2*N);
r = (r<=p(i))-(r>p(i));
  data = r*g;
  [V,x] = histcounts(data,histbin);
  V = V/M;
  x = (x(1:end-1)+x(2:end))/2;
  zeta1(i) = V*qfunc(sqrt(SNR)*sinc(t_0)-x');
  zeta2(i) = V*qfunc(sqrt(SNR)*sinc(t_0)+x');

end
epsilon = log((1-max(zeta1,zeta2))./min(zeta1,zeta2));
%epsilon_bound = log((1-max(minzeta1,minzeta2))./min(minzeta1,minzeta2));
error = p.*zeta2+(1-p).*zeta1;
plot(error,epsilon)
hold on
%scatter(perr,ee,'filled')
xlabel('error')
ylabel('epsilon')

