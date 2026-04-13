sinc = @(x) (x==0) + (x~=0).*sin(pi*(x+eps))./(pi*(x+eps));
qfunc = @(x) 1/2*erfc(x/sqrt(2));
p = .999; %Bernouli parameter of the input
N = 100; %range of left and right bits having ISI
M = 20000; %sample data points
histbin = 1000; %histogram bins
SNR = 1;
r = rand(M,2*N);
r = (r<=p)-(r>p);
%tau = [0 0.05 0.1 : 0.1 : 1];
alpha = [0.01 0.1 .2 .5 1 2 5 10 20];
% mm = (2*p-1)*(1-sinc(t0))*sqrt(SNR);
% MM = SNR*(4*p*(1-p)*(1-(sinc(t0)).^2))+mm.^2;
% LB = qfunc(sqrt(SNR)*sinc(t0)+mm)+qfunc(sqrt(SNR)*sinc(t0)-mm);
epsilon = zeros(size(alpha));
zeta1 = epsilon;
zeta2 = epsilon;
% minzeta1= epsilon;
% minzeta2 = epsilon;
% MP = epsilon;

for i = 1 : length(alpha) 
  t0 = betarnd(alpha(i),1,2*N,M);
  g = sqrt(SNR)*sinc([-N:-1 1:N]'+t0);
  data = diag(r*g);
  [V,x] = histcounts(data,histbin);
  V = V/M;
  x = (x(1:end-1)+x(2:end))/2;
  zeta1(i) = V*qfunc(sqrt(SNR)*sinc(betarnd(alpha(i),1,histbin,1))-x');
  zeta2(i) = V*qfunc(sqrt(SNR)*sinc(betarnd(alpha(i),1,histbin,1))+x');
end
epsilon = log((1-max(zeta1,zeta2))./min(zeta1,zeta2));
% epsilon_bound = log((1-max(minzeta1,minzeta2))./min(minzeta1,minzeta2));
 error = p*zeta2+(1-p)*zeta1;

hold on
plot(alpha,epsilon)
% figure
%   plot(epsilon,error)
%   hold on
%   perr = 1./(1+exp(epsilon));
%   plot(epsilon,perr,'r')
% %plot(t0,zeta1,'b',t0,zeta2,'r')
