function ed7f_participant(configFile,index)
% Current continuous OF/PG features for ED7f. Original numerical reduction.
% One explicit participant index; input paths and cohort order are external.
c=jsondecode(fileread(configFile));
assert(isequal(c.method_order(:),{'OF';'PG'}),'method_order must be OF, PG');
S=load(c.subject_list_file,'subjectList');ids=S.subjectList;
assert(numel(ids)==c.n_subjects && numel(unique(ids))==c.n_subjects);
assert(isscalar(index) && index>=1 && index<=c.n_subjects && fix(index)==index);
subject=ids{index};
E=load(c.events_file,'Events');assert(size(E.Events,1)==c.n_subjects);
assert(all(ismember(E.Events(:),[0 1 2])));
K=load(c.coordinate_file,'cii_mask_left','cii_mask_right');
[~,~,~,~,a]=load_cortical_atlas('HCPex_22','L',c.data_root);
[~,~,~,~,b]=load_cortical_atlas('HCPex_22','R',c.data_root);
mask=[a b];assert(nnz(mask)==45990);
signal_file=fullfile(c.signal_root,subject,'TC_mesh_r_f_zscore.mat');
A=load(signal_file,'data');T=size(A.data.BrainImg_lh,3)-1;
assert(size(A.data.BrainImg_rh,3)-1==T && size(E.Events,2)>=T);
out=ed_output_directory(fullfile(c.output_root,sprintf('participant_%04d',index)));
cope=zeros(nnz(mask),4,2);frames=zeros(1,2);
for m=1:2
    method=c.method_order{m};assert(any(strcmp(method,{'OF','PG'})));
    for h=1:2
        if h==1,B=A.data.BrainImg_lh;native_mask=K.cii_mask_left;
        else,B=A.data.BrainImg_rh;native_mask=K.cii_mask_right;end
        [Ux,Uy]=estimate_velocity(B,native_mask,method,c.rho,c.tau,c.sigma);
        if h==1,Lx=Ux;Ly=Uy;else,Rx=Ux;Ry=Uy;end
    end
    if strcmp(method,'PG')
        Ux=convn(cat(2,Lx(:,1:end-1,:),Rx),ones(2,2,2)/8,'valid');
        Uy=convn(cat(2,Ly(:,1:end-1,:),Ry),ones(2,2,2)/8,'valid');
    else
        Ux=cat(2,Lx,Rx);Uy=cat(2,Ly,Ry);
    end
    assert(size(Ux,1)==200 && size(Ux,2)==500 && size(Ux,3)==T);
    [D,C]=velocity_derivatives(Ux,Uy,mask,c.filtSigma,1,0);
    frames(m)=size(D,3);ev=E.Events(index,1:T)';X=[ones(T,1),ev==2,ev==1];
    assert(rank(X)==3);
    for k=1:4
        if k<=2,Y=grid_to_vector(D,mask)';else,Y=grid_to_vector(C,mask)';end
        if mod(k,2)==0,Y=-Y;end
        Y=max(Y,0);assert(all(isfinite(Y(:))));
        cope(:,k,m)=fit_gls_ar1(Y,X,[0;1;-1])';
    end
end
assert(all(frames==T) && all(isfinite(cope(:))));
save(fullfile(out,'cope.mat'),'cope','index','subject','frames','c','signal_file','-v7');
end
