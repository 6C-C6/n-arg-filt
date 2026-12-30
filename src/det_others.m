% valid_frs=[200:454,560:923,953:1450,1591:2565];
% rest: [455:559,924:952,1451:1591]
valid_frs_b=[2045,2046,2445];
valid_fqs=[1080/3.5+0.05656,1080/3.5-0.03223,1080/8-0.01895];
phase_base=(valid_frs_b-1)*1001/30000;
ph_offset=valid_fqs/1080.*((1:1080)'+156+permute([0,0.5],[1,3,2]));
phase_lines=phase_base+ph_offset;
sec_shift=floor(ph_offset/256+0.5)-floor((ph_offset+phase_base)/256);
sec_lines=floor(mod(mod(phase_lines,1)*256+sec_shift,256))+1;
% abort;
% sec_cnts0=accumarray(reshape(sec_lines,[],1),1);
accum=zeros(1601+16,256,3);%-800~800
all_cnt=zeros(1,256);
line_lim=1080;%prevent err from freq diff
for u=1:3
    sec_cnts=zeros(1601,256);
    targ_pos=valid_frs_b(u);
    for v=1:line_lim
        samp=shifts(v,:,targ_pos);%2*1*1
        if any(abs(samp)>800)
            continue;%invalid line
        end
        for w=1:2
            tmp_sec=sec_lines(v,u,w);
            sec_cnts(samp+801,tmp_sec)=sec_cnts(samp+801,tmp_sec)+1;
        end
    end
    accum(:,:,u)=conv2(sec_cnts,gausswin(17));%./max(sum(sec_cnts,1),1);
    all_cnt=all_cnt+sum(sec_cnts,1);

end
est_vals=nan(1,256);
abn_cnt=0;
for u=1:256
    if all_cnt(u)<5
        continue;
    end
    [x,y]=max(sum(accum(:,u,:),3),[],1);
    if x/all_cnt(u)<0.3
        abn_cnt=abn_cnt+1;
        continue;
    end

    x2=max(sum(accum([1:y-7,y+7:end],u,:),3),[],1);
    if x2/x>0.65
        abn_cnt=abn_cnt+1;
        continue;
    end
    est_vals(u)=y-9-800;
end
%%
repl_rate=0.5;%use chunk data in replace of previous ones
valid_frs_b=[455:559,924:952,1451:1591];%275 vals
valid_fqs=540;
phase_base=(valid_frs_b-1)*1001/30000;
ph_offset=valid_fqs/1080.*((1:1080)'+156+permute([0,0.5],[1,3,2]));
phase_lines=phase_base+ph_offset;
sec_shift=floor(ph_offset/256+0.5)-floor((ph_offset+phase_base)/256);
sec_lines=floor(mod(mod(phase_lines,1)*256+sec_shift,256))+1;

est_vals_b=est_vals;
assigns=zeros(1080,275);
sw_mat=[0,1;1,0];
prev_unassinged=1e10;
unassinged=sum(assigns==0,'all');
assi_cnt=0;
while(prev_unassinged>unassinged)
    prev_unassinged=unassinged;
    for u=1:275
        targ_pos=valid_frs_b(u);
        for v=1:1080
            if assigns(v,u)~=0
                continue;%done
            end
            samp=shifts(v,:,targ_pos);
            if any(abs(samp)>800)
                assigns(v,u)=-1;
                continue;%invalid line
            end

            tmp_sec=permute(sec_lines(v,u,:),[3,1,2]);
            if(all(isnan(est_vals_b(tmp_sec))))
                %do nothing
                continue;%can't det currently
            elseif(all(~isnan(est_vals_b(tmp_sec))))
                %double det
                x=sum((samp-est_vals_b(tmp_sec)).^2);
                y=sum((samp*sw_mat-est_vals_b(tmp_sec)).^2);
                if(min(x,y)>32)
                    %abnormal
                    assigns(v,u)=-1;
                    continue;
                end
                assigns(v,u)=1+(y<x);%no switch:1; switch:2
            else
                %single det
                est_sw=isnan(est_vals_b(tmp_sec(1)));
                est_valb=est_vals_b(tmp_sec(1+est_sw));
                x=(samp(1)-est_valb).^2;
                y=(samp(2)-est_valb).^2;
                if(min(x,y)>16)
                    %abnormal
                    assigns(v,u)=-1;
                    continue;
                end
                assigns(v,u)=1+xor(y<x,est_sw);%no switch:1; switch:2
            end
        end
    end
    unassinged=sum(assigns==0,'all');
    assi_cnt=assi_cnt+1;
    %modify est_vals_b
    % tbd
    sec_cnts_b=zeros(1601,256);
    for u=1:275
        targ_pos=valid_frs_b(u);
        for v=1:1080
            if assigns(v,u)>0
                samp=shifts(v,:,targ_pos);
                tmp_sec=permute(sec_lines(v,u,:),[3,1,2]);
                if assigns(v,u)==2
                    samp=samp*sw_mat;
                end
                for w=1:2
                    sec_cnts_b(samp(w)+801,tmp_sec(w))=sec_cnts_b(samp(w)+801,tmp_sec(w))+1;
                end
            end
        end
    end
    all_cnt_b=sum(sec_cnts_b,1);
    accum_b=conv2(sec_cnts_b,gausswin(17));
    est_vals_b=nan(1,256);
    abn_cnt_b=0;
    for u=1:256
        if all_cnt_b(u)<5
            continue;
        end
        [x,y]=max(sum(accum_b(:,u,:),3),[],1);
        if x/all_cnt_b(u)<0.3
            abn_cnt_b=abn_cnt_b+1;
            continue;
        end
        est_vals_b(u)=y-9-800;
    end
    for u=1:256
        if(~isnan(est_vals(u)))
            if(isnan(est_vals_b(u)))
                est_vals_b(u)=est_vals(u);
            else
                est_vals_b(u)=repl_rate*(est_vals_b(u)-est_vals(u))+est_vals(u);
            end
        end
    end
end

%%
x=-0.5:1e-3:0.5;
rest_frs=setdiff(1:2565,valid_frs_b);
tmp2=zeros(size(rest_frs,2),size(x,2));
eq_lim=15;
for m=1:size(rest_frs,2)
    n=rest_frs(m);
    tmp_fs=x+fq_tune(n);
    ph_offset=tmp_fs/1080.*((1:1080)'+156+permute([0,0.5],[1,3,2]));
    phase_base=(n-1)*1001/30000;
    phase_lines=phase_base+ph_offset;
    sec_shift=floor(ph_offset/256+0.5)-floor((ph_offset+phase_base)/256);
    sec_lines=floor(mod(mod(phase_lines,1)*256+sec_shift,256))+1;
    tmp=sum((permute(shifts(:,:,n),[1,3,2])-est_vals_b(sec_lines(:,:,[1,2]))).^2,3)<eq_lim^2*2;%strict
    tmp=or(tmp,sum((permute(shifts(:,:,n),[1,3,2])-est_vals_b(sec_lines(:,:,[2,1]))).^2,3)<eq_lim^2);
    tmp_valid=sum(all(~isnan(est_vals_b(sec_lines)),3),1);
    tmp2(m,:)=sum(tmp,1)./tmp_valid;
end
[u,v]=max(tmp2,[],2);
fq_fine=fq_tune;
fq_fine(rest_frs)=fq_tune(rest_frs)+x(v);


%%
repl_rate=0.2;%no replace
valid_frs_c=setdiff(rest_frs,1:20);
valid_fqs=fq_fine(valid_frs_c);
phase_base=(valid_frs_c-1)*1001/30000;
ph_offset=valid_fqs/1080.*((1:1080)'+156+permute([0,0.5],[1,3,2]));
phase_lines=phase_base+ph_offset;
sec_shift=floor(ph_offset/256+0.5)-floor((ph_offset+phase_base)/256);
sec_lines=floor(mod(mod(phase_lines,1)*256+sec_shift,256))+1;

est_vals_c=est_vals_b;
assigns=zeros(1080,size(valid_frs_c,2));
sw_mat=[0,1;1,0];
prev_unassinged=1e10;
unassinged=sum(assigns==0,'all');
assi_cnt=0;
while(prev_unassinged>unassinged)
    prev_unassinged=unassinged;
    for u=1:size(valid_frs_c,2)
        targ_pos=valid_frs_c(u);
        for v=1:1080
            if assigns(v,u)~=0
                continue;%done
            end
            samp=shifts(v,:,targ_pos);
            if any(abs(samp)>800)
                assigns(v,u)=-1;
                continue;%invalid line
            end

            tmp_sec=permute(sec_lines(v,u,:),[3,1,2]);
            if(all(isnan(est_vals_c(tmp_sec))))
                %do nothing
                continue;%can't det currently
            elseif(all(~isnan(est_vals_c(tmp_sec))))
                %double det
                x=sum((samp-est_vals_c(tmp_sec)).^2);
                y=sum((samp*sw_mat-est_vals_c(tmp_sec)).^2);
                if(min(x,y)>32)
                    %abnormal
                    assigns(v,u)=-min(x,y);
                    continue;
                end
                assigns(v,u)=1+(y<x);%no switch:1; switch:2
            else
                %single det
                est_sw=isnan(est_vals_c(tmp_sec(1)));
                est_valc=est_vals_c(tmp_sec(1+est_sw));
                x=(samp(1)-est_valc).^2;
                y=(samp(2)-est_valc).^2;
                if(min(x,y)>16)
                    %abnormal
                    assigns(v,u)=-min(x,y);
                    continue;
                end
                assigns(v,u)=1+xor(y<x,est_sw);%no switch:1; switch:2
            end
        end
    end
    unassinged=sum(assigns==0,'all');
    assi_cnt=assi_cnt+1;
    %modify est_vals_c
    % tbd
    sec_cnts_c=zeros(1601,256);
    for u=1:size(valid_frs_c,2)
        targ_pos=valid_frs_c(u);
        for v=1:1080
            if assigns(v,u)>0
                samp=shifts(v,:,targ_pos);
                tmp_sec=permute(sec_lines(v,u,:),[3,1,2]);
                if assigns(v,u)==2
                    samp=samp*sw_mat;
                end
                for w=1:2
                    sec_cnts_c(samp(w)+801,tmp_sec(w))=sec_cnts_c(samp(w)+801,tmp_sec(w))+1;
                end
            end
        end
    end
    all_cnt_c=sum(sec_cnts_c,1);
    accum_c=conv2(sec_cnts_c,gausswin(17));
    est_vals_c=nan(1,256);
    abn_cnt_c=0;
    for u=1:256
        if all_cnt_c(u)<5
            continue;
        end
        [x,y]=max(sum(accum_c(:,u,:),3),[],1);
        if x/all_cnt_c(u)<0.3
            abn_cnt_c=abn_cnt_c+1;
            continue;
        end
        est_vals_c(u)=y-9-800;
    end
    for u=1:256
        if(~isnan(est_vals_b(u)))
            if(isnan(est_vals_c(u)))
                est_vals_c(u)=est_vals_b(u);
            else
                est_vals_c(u)=repl_rate*(est_vals_c(u)-est_vals_b(u))+est_vals_b(u);
            end
        end
    end
end

%%
shiftpool=est_vals_c;