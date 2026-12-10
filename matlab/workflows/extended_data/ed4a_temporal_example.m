function ed4a_temporal_example(configFile)
% Adopted ED4a descriptive example. No pooled-sample inferential test.
% Randomize the full time series before selecting the 101-frame signal window.
c=jsondecode(fileread(configFile));
out=ed_output_directory(c.output_dir);
K=load(c.coordinate_file,'cii_mask_left');mask=K.cii_mask_left;
assert(all(ismember(mask(:),[0 1])),'Binary mask required');
vMask=conv2(double(mask),ones(2)/4,'valid')==1;
S=load(c.signal_file,'data');X=ed4a_grid_to_vector(S.data.BrainImg_lh,mask);clear S
[Y,spectrum_audit]=ed4a_temporal_phase(X,c.seed);
window=c.signal_first:c.signal_last;t=c.velocity_first:c.velocity_last;
assert(window(end)<=size(X,2) && t(end)<numel(window),'Frame bounds');
real_signal=ed4a_vector_to_grid(X(:,window),mask);
surrogate_signal=ed4a_vector_to_grid(Y(:,window),mask);clear X Y
edges_div=-2:.05:2;edges_curl=-2:.01:2;
prob_div=zeros(2,80);prob_curl=zeros(2,400);
variances=zeros(2,2);counts=zeros(2,2);tails=zeros(2,2);
for branch=1:2
    if branch==1,A=real_signal;else,A=surrogate_signal;end
    [ux,uy]=ed4a_estimate_velocity(A,mask,c.rho,c.tau,c.sigma);
    [d,w]=ed4a_velocity_derivatives(ux(:,:,t),uy(:,:,t),vMask,c.divcurl_sigma,0);
    valid=repmat(vMask,1,1,numel(t));
    for field=1:2
        if field==1,values=d(valid);edges=edges_div;else,values=w(valid);edges=edges_curl;end
        assert(all(isfinite(values)));
        pr=histcounts(values,edges)/numel(values);
        if field==1,prob_div(branch,:)=pr;else,prob_curl(branch,:)=pr;end
        variances(branch,field)=var(values);counts(branch,field)=numel(values);
        tails(branch,field)=1-sum(pr);
    end
end
variance_ratio=variances(1,:)./variances(2,:);
save(fullfile(out,'ed4a_temporal.mat'),'prob_div','prob_curl','edges_div','edges_curl', ...
    'variances','variance_ratio','counts','tails','spectrum_audit','c','-v7');
end
