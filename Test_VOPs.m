[file, path]=uigetfile('.mat','Select SAR matrices','MultiSelect','off');
filename_in=[path '/' file];
load([path '/' file])

[file, path]=uigetfile('.mat','Select VOPs','MultiSelect','off');
filename_in=[path '/' file];
load([path '/' file])


N_test = 1e5;
[Nch,~,Nvop]=size(VOP);
SAR_full = zeros(N_test,1);
SAR_VOP = zeros(N_test,1);
SARwc = real(max(max(pageeig(matrices))));
for a = 1:N_test
    x = randn(Nch,1) + 1i*randn(Nch,1);
    x=x/norm(x);
    SAR_VOP(a)=max(real(pagemtimes(pagemtimes(x',VOP),x)));
    SAR_full(a)=max(real(pagemtimes(pagemtimes(x',matrices),x)));
end
meanError = median(SAR_VOP./SAR_full);
disp(['Median Error: ' num2str(meanError)])
figure(2)
scatter(SAR_full,SAR_VOP,'.')
hold on
plot([0, SARwc],[0, SARwc])
hold off
