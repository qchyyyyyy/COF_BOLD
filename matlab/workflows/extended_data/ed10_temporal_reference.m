% HISTORICAL SOURCE REFERENCE ONLY. See docs/AMENDMENT.md.
% Original temporal partial-correlation section; data layout remains historical.
clear;clc

addpath(genpath('functions'));

hemisphere = {'lh','rh'};
parcellation = 'Yeo2011_7networks';%'Yeo2011_7networks''HCPex_22''Yeo2011_17networks''HCPex_360'
[mask_L,label_L,oi_x_L,oi_y_L,V_mask_L] = masklabel(parcellation,'L');
[mask_R,label_R,oi_x_R,oi_y_R,V_mask_R] = masklabel(parcellation,'R');
mask = [mask_L(:,1:end-1) mask_R];
label = [label_L(:,1:end-1) label_R];
oi_x = [oi_x_L;oi_x_R+251];
oi_y = [oi_y_L;oi_y_R];
V_mask = [V_mask_L V_mask_R];
clearvars mask_L mask_R label_L label_R oi_x_L oi_x_R oi_y_L oi_y_R V_mask_L V_mask_R

pattern_names_old = {'Source','Sink','CCVortex','CVortex'};
pattern_names = {'diverging','converging','CC-spiral','C-spiral'};
Method = {'OF','PG','COF'};
method_color = [189 215 238; 248 203 173; 197 224 180]/255;

Condition = 'tfMRI';
Session = 'WM';
PE = 'LR';
Experiment = [Condition '_' Session '_' PE];
Block_name = {'0_Back_Body','0_Back_Face',...
    '0_Back_Place','0_Back_Tools',...
    '2_Back_Body','2_Back_Face',...
    '2_Back_Place','2_Back_Tools'};

results_path = ['data/results/HCP_3T/' Experiment '/group/'];

load([results_path Experiment '_Sublist.mat'],'SubjectList');
load([results_path Experiment '_info.mat'],'Stim_Type_subs','Acc','RT');

if strcmp(Session,'WM')
    Acc(Acc==0)=nan;
end

Subind = sum((squeeze(Stim_Type_subs(:,3,:))-[8;1;6;4;5;7;2;3]).^2)==0 & ~isnan(sum(Acc,2))';
Stim_Type_subs = Stim_Type_subs(:,:,Subind);
meanStimType = mean(Stim_Type_subs,3);
meanStimType(:,2) = meanStimType(:,1) + meanStimType(:,2);

Delay = 0;
T = 404;
Events = zeros(T,1);

for i_block = 1:size(Stim_Type_subs,1)
    idx = round(meanStimType(i_block,1)):round(meanStimType(i_block,2))-1;
    idx = idx+Delay;
    idx(idx>404)=[];idx(idx<1)=[];
    if idx>38; idx = idx(1:38); end
    Events(idx) = meanStimType(i_block,3);
    % length(idx)
end


idx_block = 1:8;
Acc = Acc(Subind,idx_block);

[Acc, lambda] = boxcox(Acc(:));
Acc = reshape(Acc,[],length(idx_block));

RT = RT(Subind,idx_block);
Threshold = 0;

Acc_block = zeros([nnz(Subind) T]);RT_block = Acc_block;
for i_block = 1:8
    for i_sub = 1:nnz(Subind)
        Acc_block(i_sub,Events==i_block) = Acc(i_sub,i_block);
        RT_block(i_sub,Events==i_block) = RT(i_sub,i_block);
    end
end

SubjectList = SubjectList(Subind);

behav_info = readtable('data/HCP_3T/unrestricted_qchyyyyyy_11_22_2021_0_28_6.csv');
behav_info = behav_info(ismember(behav_info.Subject,str2num(cell2mat(SubjectList))),:);

sub_gender = behav_info.Gender;
sub_gender_bi = zeros(size(sub_gender));
sub_gender_bi(cellfun(@(x) x=='M',sub_gender))=1;
sub_age = behav_info.Age;
sub_age = cellfun(@(x) split(x,'-'), sub_age,'UniformOutput',false);
[sub_age{cell2mat(cellfun(@(x) length(x)<2,sub_age,'UniformOutput',false))}] = deal({'36';'36'});
sub_age = cell2mat(cellfun(@(x) (str2double(x{1})+str2double(x{2}))/2, sub_age,'UniformOutput',false));

font_size = 6;
line_width = 0.5;
figure('color','w');
set(gcf,'Units','centimeters');
set(gcf,'Position',[1,1,18,12]);
set(findall(gcf,'-property','LineWidth'),'LineWidth',line_width);
set(findall(gcf,'-property','FontName'),'FontName','Arial');
set(findall(gcf,'-property','FontUnits'),'FontUnits','points');
set(findall(gcf,'-property','FontSize'),'FontSize',font_size);


tt = tiledlayout(3,2,"TileSpacing","tight","Padding",'tight');
% tt21 = tiledlayout(tt2,3,4,"TileSpacing","tight","Padding",'tight');
% tt21.Layout.Tile = 1;
% tt22 = tiledlayout(tt2,3,4,"TileSpacing","tight","Padding",'tight');
% tt22.Layout.Tile = 2;

CC = [0.92 0.69 0.12;...
    0.85 0.32 0.10;...
    0.5 0.8 0.3;
    0 0.44 0.74];
YY = [-0.3 0.3];
line_width = 1;

idx_0B = find(Events<5 & Events>0);
idx_2B = find(Events>4);

for i_method = 3

    Num_L = load([results_path Experiment '_numPattern_global_' hemisphere{1} '_' Method{i_method} '.mat']);
    Num_R = load([results_path Experiment '_numPattern_global_' hemisphere{2} '_' Method{i_method} '.mat']);
    % ---------- correlate with behaviour performance ----------

    NumSource = Num_L.NumSource(Subind,:) + Num_R.NumSource(Subind,:);
    NumSink = Num_L.NumSink(Subind,:) + Num_R.NumSink(Subind,:);
    NumCCVortex = Num_L.NumCCVortex(Subind,:) + Num_R.NumCCVortex(Subind,:);
    NumCVortex = Num_L.NumCVortex(Subind,:) + Num_R.NumCVortex(Subind,:);

    % NumSource = mean(NumSource(:,Events==0),2) - NumSource;
    % NumSink = mean(NumSink(:,Events==0),2) - NumSink;
    % NumCCVortex = mean(NumCCVortex(:,Events==0),2) - NumCCVortex;
    % NumCVortex = mean(NumCVortex(:,Events==0),2) - NumCVortex;

    Time = 1:size(NumSource,2);

    rho = []; p = [];
    for t = 404:-1:1
        [rho(t,1),p(t,1)] = partialcorr(Acc_block(:,t),NumSource(:,t),[sub_age sub_gender_bi],'rows','pairwise');
        [rho(t,2),p(t,2)] = partialcorr(Acc_block(:,t),NumSink(:,t),[sub_age sub_gender_bi],'rows','pairwise');
        [rho(t,3),p(t,3)] = partialcorr(Acc_block(:,t),NumCCVortex(:,t),[sub_age sub_gender_bi],'rows','pairwise');
        [rho(t,4),p(t,4)] = partialcorr(Acc_block(:,t),NumCVortex(:,t),[sub_age sub_gender_bi],'rows','pairwise');
    end
    Corr_results(i_method).rho_acc = rho;
    Corr_results(i_method).p_acc = p;

    for i_pattern = 4:-1:1
        rho_Acc_mean_0B(i_pattern,i_method) = mean(rho(idx_0B,i_pattern));
        rho_Acc_mean_2B(i_pattern,i_method) = mean(rho(idx_2B,i_pattern));
        rho_Acc_std_0B(i_pattern,i_method) = std(rho(idx_0B,i_pattern));
        rho_Acc_std_2B(i_pattern,i_method) = std(rho(idx_2B,i_pattern));
        p_Acc_mean_0B(i_pattern,i_method) = mean(p(idx_0B,i_pattern));
        p_Acc_mean_2B(i_pattern,i_method) = mean(p(idx_2B,i_pattern));
        p_Acc_std_0B(i_pattern,i_method) = std(p(idx_0B,i_pattern));
        p_Acc_std_2B(i_pattern,i_method) = std(p(idx_2B,i_pattern));
    end
    
    [rho_all(1,1),p_all(1,1)] = partialcorr(mean(Acc_block(:,idx_0B),2),mean(NumSource(:,idx_0B),2),[sub_age sub_gender_bi],'rows','pairwise');
    [rho_all(2,1),p_all(2,1)] = partialcorr(mean(Acc_block(:,idx_0B),2),mean(NumSink(:,idx_0B),2),[sub_age sub_gender_bi],'rows','pairwise');
    [rho_all(3,1),p_all(3,1)] = partialcorr(mean(Acc_block(:,idx_0B),2),mean(NumCCVortex(:,idx_0B),2),[sub_age sub_gender_bi],'rows','pairwise');
    [rho_all(4,1),p_all(4,1)] = partialcorr(mean(Acc_block(:,idx_0B),2),mean(NumCVortex(:,idx_0B),2),[sub_age sub_gender_bi],'rows','pairwise');
    [rho_all(1,2),p_all(1,2)] = partialcorr(mean(Acc_block(:,idx_2B),2),mean(NumSource(:,idx_2B),2),[sub_age sub_gender_bi],'rows','pairwise');
    [rho_all(2,2),p_all(2,2)] = partialcorr(mean(Acc_block(:,idx_2B),2),mean(NumSink(:,idx_2B),2),[sub_age sub_gender_bi],'rows','pairwise');
    [rho_all(3,2),p_all(3,2)] = partialcorr(mean(Acc_block(:,idx_2B),2),mean(NumCCVortex(:,idx_2B),2),[sub_age sub_gender_bi],'rows','pairwise');
    [rho_all(4,2),p_all(4,2)] = partialcorr(mean(Acc_block(:,idx_2B),2),mean(NumCVortex(:,idx_2B),2),[sub_age sub_gender_bi],'rows','pairwise');

    Corr_results(i_method).rho_acc_all = rho_all;
    Corr_results(i_method).p_acc_all = p_all;

    nexttile
    for t = 1:length(meanStimType)
        XX = [meanStimType(t,1)+Delay meanStimType(t,2)+Delay meanStimType(t,2)+Delay meanStimType(t,1)+Delay];
        if meanStimType(t,3)>=5
            pp_2B = patch(XX,[YY(1)+0.5 YY(1)+0.5 YY(2)-0.5 YY(2)-0.5],[0.8 0.8 0.8],'edgecolor','none');hold on
        else
            pp_0B = patch(XX,[YY(1)+0.5 YY(1)+0.5 YY(2)-0.5 YY(2)-0.5],[0.96 0.96 0.96],'edgecolor','none');hold on
        end
    end
    p3 = plot(Time,rho(:,3),'Color',CC(3,:),'LineWidth',line_width);hold on
    p4 = plot(Time,rho(:,4),'Color',CC(4,:),'LineWidth',line_width);hold on
    p1 = plot(Time,rho(:,1),'Color',CC(1,:),'LineWidth',line_width);hold on
    p2 = plot(Time,rho(:,2),'Color',CC(2,:),'LineWidth',line_width);hold on

    rho(isnan(rho))=[];p(isnan(p))=[];
    [~,idx] = min(abs(p-0.05));
    plot(Time,rho(idx)*ones(size(Time)),'Color','k','LineWidth',0.3,'LineStyle','--');hold on
    plot(Time,-rho(idx)*ones(size(Time)),'Color','k','LineWidth',0.3,'LineStyle','--');hold on
    plot(Time,zeros(size(Time)),'Color','k','LineWidth',0.7);

    xlim([Time(1) Time(end)]);
    ylabel('correlation with Acc')
    if i_method==3; xlabel('Time (TR)'); end
    % if i_method==3
    %     ll = legend([pp_2B,pp_0B,p1,p2,p3,p4],'2-back','0-back',pattern_names{1},pattern_names{2},pattern_names{3},pattern_names{4});
    %     set(ll,'AutoUpdate','off');
    %     ll.Box="off";
    %     ll.Location="layout";
    %     ll.Orientation="horizontal";
    %     ll.NumColumns=6;
    % end
    
    rho = []; p = [];
    for t = 404:-1:1
        [rho(t,1),p(t,1)] = partialcorr(RT_block(:,t),NumSource(:,t),[sub_age sub_gender_bi],'rows','pairwise');
        [rho(t,2),p(t,2)] = partialcorr(RT_block(:,t),NumSink(:,t),[sub_age sub_gender_bi],'rows','pairwise');
        [rho(t,3),p(t,3)] = partialcorr(RT_block(:,t),NumCCVortex(:,t),[sub_age sub_gender_bi],'rows','pairwise');
        [rho(t,4),p(t,4)] = partialcorr(RT_block(:,t),NumCVortex(:,t),[sub_age sub_gender_bi],'rows','pairwise');
    end
    
    Corr_results(i_method).rho_rt = rho;
    Corr_results(i_method).p_rt = p;

    for i_pattern = 4:-1:1
        rho_RT_mean_0B(i_pattern,i_method) = mean(rho(idx_0B,i_pattern));
        rho_RT_mean_2B(i_pattern,i_method) = mean(rho(idx_2B,i_pattern));
        rho_RT_std_0B(i_pattern,i_method) = std(rho(idx_0B,i_pattern));
        rho_RT_std_2B(i_pattern,i_method) = std(rho(idx_2B,i_pattern));
        p_RT_mean_0B(i_pattern,i_method) = mean(p(idx_0B,i_pattern));
        p_RT_mean_2B(i_pattern,i_method) = mean(p(idx_2B,i_pattern));
        p_RT_std_0B(i_pattern,i_method) = std(p(idx_0B,i_pattern));
        p_RT_std_2B(i_pattern,i_method) = std(p(idx_2B,i_pattern));
    end
    
    [rho_all(1,1),p_all(1,1)] = partialcorr(mean(RT_block(:,idx_0B),2),mean(NumSource(:,idx_0B),2),[sub_age sub_gender_bi],'rows','pairwise');
    [rho_all(2,1),p_all(2,1)] = partialcorr(mean(RT_block(:,idx_0B),2),mean(NumSink(:,idx_0B),2),[sub_age sub_gender_bi],'rows','pairwise');
    [rho_all(3,1),p_all(3,1)] = partialcorr(mean(RT_block(:,idx_0B),2),mean(NumCCVortex(:,idx_0B),2),[sub_age sub_gender_bi],'rows','pairwise');
    [rho_all(4,1),p_all(4,1)] = partialcorr(mean(RT_block(:,idx_0B),2),mean(NumCVortex(:,idx_0B),2),[sub_age sub_gender_bi],'rows','pairwise');
    [rho_all(1,2),p_all(1,2)] = partialcorr(mean(RT_block(:,idx_2B),2),mean(NumSource(:,idx_2B),2),[sub_age sub_gender_bi],'rows','pairwise');
    [rho_all(2,2),p_all(2,2)] = partialcorr(mean(RT_block(:,idx_2B),2),mean(NumSink(:,idx_2B),2),[sub_age sub_gender_bi],'rows','pairwise');
    [rho_all(3,2),p_all(3,2)] = partialcorr(mean(RT_block(:,idx_2B),2),mean(NumCCVortex(:,idx_2B),2),[sub_age sub_gender_bi],'rows','pairwise');
    [rho_all(4,2),p_all(4,2)] = partialcorr(mean(RT_block(:,idx_2B),2),mean(NumCVortex(:,idx_2B),2),[sub_age sub_gender_bi],'rows','pairwise');

    Corr_results(i_method).rho_rt_all = rho_all;
    Corr_results(i_method).p_rt_all = p_all;

    nexttile
    for i = 1:length(meanStimType)
        XX = [meanStimType(i,1)+Delay meanStimType(i,2)+Delay meanStimType(i,2)+Delay meanStimType(i,1)+Delay];
        if meanStimType(i,3)>=5
            pp_2B = patch(XX,[YY(1)+0.5 YY(1)+0.5 YY(2)-0.5 YY(2)-0.5],[0.8 0.8 0.8],'edgecolor','none');hold on
        else
            pp_0B = patch(XX,[YY(1)+0.5 YY(1)+0.5 YY(2)-0.5 YY(2)-0.5],[0.96 0.96 0.96],'edgecolor','none');hold on
        end
    end
    p3 = plot(Time,rho(:,3),'Color',CC(3,:),'LineWidth',line_width);hold on
    p4 = plot(Time,rho(:,4),'Color',CC(4,:),'LineWidth',line_width);hold on
    p1 = plot(Time,rho(:,1),'Color',CC(1,:),'LineWidth',line_width);hold on
    p2 = plot(Time,rho(:,2),'Color',CC(2,:),'LineWidth',line_width);hold on

    rho(isnan(rho))=[];p(isnan(p))=[];
    [~,idx] = min(abs(p-0.05));
    plot(Time,rho(idx)*ones(size(Time)),'Color','k','LineWidth',0.3,'LineStyle','--');hold on
    plot(Time,-rho(idx)*ones(size(Time)),'Color','k','LineWidth',0.3,'LineStyle','--');hold on
    plot(Time,zeros(size(Time)),'Color','k','LineWidth',0.7);

    xlim([Time(1) Time(end)]);
    ylabel('correlation with RT')
    if i_method==3; xlabel('Time (TR)'); end
end

set(findall(gcf,'-property','LineWidth'),'LineWidth',line_width);
set(findall(gcf,'-property','FontName'),'FontName','Arial');
set(findall(gcf,'-property','FontUnits'),'FontUnits','points');
set(findall(gcf,'-property','FontSize'),'FontSize',font_size);