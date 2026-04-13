sinc = @(x) (x==0) + (x~=0).*sin(pi*(x+eps))./(pi*(x+eps));
qfunc = @(x) 1/2*erfc(x/sqrt(2));

SNR = 10;

emax = log((1-qfunc(sqrt(SNR)))/qfunc(sqrt(SNR)));
e = [0 : emax/10000 : emax];

tau = zeros(size(e));

for i = 1 : length(e)

    func = @(x) qfunc(x) - exp(e(i))*qfunc(sqrt(SNR));
    a = fzero(func,0); % Qinverse

    func = @(x) sinc(x) - .5*(1-a/sqrt(SNR));
    tau(i) = max(fzero(func,.5),0);
end
%tau(end) = 0;

plot(e,tau)

   