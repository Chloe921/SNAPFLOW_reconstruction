%IR_data = load('IR_ori0909.mat');
%in1 = IR_data.IR_ori;  

%REF_data = load('REF_ori0909.mat');
%in2 = REF_data.REF_ori;  

IR_data = load('/data/zhao/hzx/data/snapflow/20241014/IR1014_2_2.mat');
in1 = IR_data.IR2;  

REF_data = load('/data/zhao/hzx/data/snapflow/20241014/REF1014_2_2.mat');
in2 = REF_data.REF2;  


out = psir_SNAP(in1, in2);
as(out);

out_real = real(out);
min_projection = squeeze(min(out_real, [], 3));  
as(min_projection);

projection = sqrt(sum(abs(out).^2, 6));
%as(projection)

projection_real = real(projection);
max_projection = squeeze(max(projection, [], 3));  
%as(max_projection);

function out = psir_SNAP(in1, in2)
% psir
% out = psir(in1) For iSNAP. The last frame will be used for phase
% correction
% out = psir(in1, in2) For SNAP or iSNAP. in2 has the same size as in1 and
% will be used for phase correction
%

if nargin == 1 % for iSNAP
    if ndims(in1) == 4
        out = in1 .* conj(repmat(in1(:,:,:,end),[1,1,1,size(in1,4)]))...
            ./ abs(repmat(in1(:,:,:,end),[1,1,1,size(in1,4)]));
    elseif ndims(in1) == 3
        out = in1 .* conj(repmat(in1(:,:,end),[1,1,size(in1,3)]))...
            ./ abs(repmat(in1(:,:,:,end),[1,1,size(in1,3)]));
    end
elseif nargin == 2 % for SNAP or iSNAP
    % in1 - IR of SNAP, or acquisition 1 of iSNAP
    % in2 - REF of SNAP, or acquisition 2 of iSNAP
    out = in1 .* conj(in2) ./ abs(in2);
end

end