load('dHCP_fetal_qa_end_AAL_connectivity_qc_demoed.mat')
load('dHCP_fetal_demo.mat')
mat_fetal = mat;
[num_node,~,num_fetal] = size(mat_fetal);

addpath 'controllability_code'
addpath 'utils'

%% controllability 

for s = 1:num_fetal
    ac_fetal(:,s) = ave_control(mat_fetal(:,:,s));
    mc_fetal(:,s) = modal_control(mat_fetal(:,:,s));
end

ns_fetal = squeeze(mean(mat_fetal)); % network strength
demos = [double(sex) mean(ns_fetal)'];

ac_fetal_cont = regress_demos_node(ac_fetal,demos);
mc_fetal_cont = regress_demos_node(mc_fetal,demos);

demos = [double(sex) mean(ns_fetal)' age];

ac_fetal_cont_age = regress_demos_node(ac_fetal,demos);
mc_fetal_cont_age = regress_demos_node(mc_fetal,demos);

%% neonatal
load('neonatal/demographic.mat','sex','pma','ga');
load('neonatal/dHCP_qa_end_AAL_connectivity.mat');
mat_neonatal = mat;
num_neo = size(mat_neonatal,3);

for s = 1:num_neo
    ac_neonatal(:,s) = ave_control(mat_neonatal(:,:,s));
    mc_neonatal(:,s) = modal_control(mat_neonatal(:,:,s));
end


ns_neonatal = squeeze(mean(mat_neonatal)); % network strength
mat_binary = mat_neonatal;
mat_binary(mat_binary~=0)=1;
nd_neonatal = squeeze(mean(mat_binary)); % network density

demos = [double(sex) mean(ns_neonatal)'];

ac_neonatal_cont = regress_demos_node(ac_neonatal,demos);
mc_neonatal_cont = regress_demos_node(mc_neonatal,demos);
ac_neonatal_cont_age = regress_demos_node(ac_neonatal_cont,pma);
mc_neonatal_cont_age = regress_demos_node(mc_neonatal_cont,pma);

%% plot whole-brain curve
index_term = (ga>=37);
scatter(age/7,mean(ac_fetal)','filled');
hold on
scatter(pma(~index_term),mean(ac_neonatal(:,~index_term))','red','filled');
hold on
scatter(pma(index_term),mean(ac_neonatal(:,index_term))','black','filled');
ylabel('ac');xlabel('pma/week');
hold off

scatter(age/7,mean(ac_fetal_cont)','filled');
hold on
scatter(pma(~index_term),mean(ac_neonatal_cont(:,~index_term))','red','filled');
hold on
scatter(pma(index_term),mean(ac_neonatal_cont(:,index_term))','black','filled');
ylabel('Average Controllability');xlabel('pma/week');
hold off


x = [age/7;pma];
y = [mean(ac_fetal_cont)';mean(ac_neonatal_cont)'];
p = polyfit(x,y,2);
x1 = min(x):0.1:max(x);
f1 = polyval(p,x1);
figure;scatter(x,y,'filled','black');
xlabel('pma/weeks');ylabel('individual whole brain average controllability');
hold on; plot(x1,f1,'LineWidth',2); hold off




%% fetal vs preterm 

ac_preterm = ac_neonatal(:,ga<37);
mc_preterm = mc_neonatal(:,ga<37);
ac_preterm_cont = ac_neonatal_cont(:,ga<37);
mc_preterm_cont = mc_neonatal_cont(:,ga<37);
pma_preterm = pma(ga<37);
ga_preterm = ga(ga<37);
ac_preterm_cont_age = ac_neonatal_cont_age(:,ga<37);
mc_preterm_cont_age = mc_neonatal_cont_age(:,ga<37);

n_weeks = 14;
t_ac = zeros(n_weeks,1);p_ac = zeros(n_weeks,1);
t_mc = zeros(n_weeks,1);p_mc = zeros(n_weeks,1);
for n = 1:n_weeks
age_start = 25+n;
age_end = age_start+1;
preterm_index = (pma_preterm<age_end & pma_preterm>age_start);
fetal_index = (age/7<age_end & age/7>age_start);

[h,p_ac(n,1),~,t] = ttest2(mean(ac_fetal_cont(:,fetal_index))',mean(ac_preterm_cont(:,preterm_index))');
t_ac(n,1) = t.tstat;
ac_fetal_week{n,1} = mean(ac_fetal_cont(:,fetal_index))';
ac_neonatal_week{n,1} = mean(ac_preterm_cont(:,preterm_index))';
ac_fetal_week_reg{n,1} = ac_fetal_cont(:,fetal_index);
ac_neonatal_week_reg{n,1} = ac_preterm_cont(:,preterm_index);
[h,p_mc(n,1),~,t] = ttest2(mean(mc_fetal_cont(:,fetal_index))',mean(mc_preterm_cont(:,preterm_index))');
t_mc(n,1) = t.tstat;
end


p_ac_FDR = mafdr(p_ac,'BHFDR',true);
p_mc_FDR = mafdr(p_mc,'BHFDR',true);
scatter(26:25+n_weeks,t_ac,'filled')
xlabel('age/week')
% ylabel('p-value ttest2(fetal vs preterm)')
ylabel('t-value ttest2(fetal vs preterm)')

x = [26:39];
y = [t_ac];
p = polyfit(x,y,2);
x1 = min(x):0.1:max(x);
f1 = polyval(p,x1);
figure;scatter(x,y,'filled');
xlabel('age/week');ylabel('t-value ttest2(fetal vs preterm)');
hold on; 
plot(x1,f1,'LineWidth',2,'Color','black'); 
hold off
%% control network 
load '/Users/huilisun/OneDrive - Yale University/Infant_FSC_Age'/yeo_cog_net_aal.mat
ac_fetal_net = net_divid_vec(ac_fetal,net_index);
mc_fetal_net = net_divid_vec(mc_fetal,net_index); 
ac_fetal_net_cont = net_divid_vec(ac_fetal_cont,net_index);
mc_fetal_net_cont = net_divid_vec(mc_fetal_cont,net_index); 
ac_neonatal_net = net_divid_vec(ac_neonatal,net_index);
mc_neonatal_net = net_divid_vec(mc_neonatal,net_index); 
ac_neonatal_net_cont = net_divid_vec(ac_neonatal_cont,net_index);
mc_neonatal_net_cont = net_divid_vec(mc_neonatal_cont,net_index); 


%% cpm  transfer
addpath '/CPM'
index_term = pma>=37;
ac_preterm = ac_neonatal(:,~index_term);
mc_preterm = mc_neonatal(:,~index_term);
ac_preterm_cont = ac_neonatal_cont(:,~index_term);
mc_preterm_cont = mc_neonatal_cont(:,~index_term);
pma_preterm = pma(~index_term);

kf=10;pt=0.01;
% fetal -> neonatal
[age_fn_ac_pred,rp_ac,pmask_fet] = cpm_transfer_fetal(ac_fetal,age/7,...
    ac_neonatal,pma,kf,pt)
scatter_corr_plot(pma,age_fn_ac_pred)
mean(abs(pma-age_fn_ac_pred))

% neonatal -> fetal 
[age_fn_ac_pred,rp_ac,pmask_neo] = cpm_transfer_fetal(ac_neonatal,...
    pma,ac_fetal,age/7,kf,pt)
scatter_corr_plot(age/7,age_fn_ac_pred)
mean(abs(age/7-age_fn_ac_pred))



