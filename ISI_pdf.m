sinc = @(x) (x==0) + (x~=0).*sin(pi*(x+eps))./(pi*(x+eps));
qfunc = @(x) 1/2*erfc(x/sqrt(2));
p = .95; %Bernouli parameter of the input
N = 1000; %range of left and right bits having ISI
M = 30000; %sample data points
histbin = 200; %histogram bins
SNR = 1;
r = rand(M,2*N);
r = (r<=p)-(r>p);
%tau = [0 0.05 0.1 : 0.1 : 1];
t0 = .5;
% mm = (2*p-1)*(1-sinc(t0))*sqrt(SNR);
% MM = SNR*(4*p*(1-p)*(1-(sinc(t0)).^2))+mm.^2;
% LB = qfunc(sqrt(SNR)*sinc(t0)+mm)+qfunc(sqrt(SNR)*sinc(t0)-mm);
% minzeta1= epsilon;
% minzeta2 = epsilon;
% MP = epsilon;
g = sqrt(SNR)*sinc([-N:-1 1:N]'+t0);
i = 1;
data = r*g(:,i);
histogram(data,histbin)