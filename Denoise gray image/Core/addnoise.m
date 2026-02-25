function [nimg,ind]=addnoise(img,r,type)
    % Add noise to img.
    % input:
    % img is the original image without noise
    % r is the percentage of the impulse noise.
    % type  'sp' salt and pepper; 'rd' random impulse noise.
    % output: 
    % nimg is the noise image
    % ind is a boolean matrix. If the (i,j)-entry is true, then (i,j)-entry of the image is a noise.

    verbose = 0; % for the export of noise image and PSNR
    [n,m]=size(img);
    nimg=img;
    ran=rand(n,m);
    ind=zeros(n,m);

    index=find(ran<=r/2);
    ind(index)=1; 
    if type=='sp'
        nimg(index)=0; % pepper noise
    elseif type=='rd'
        nimg(index)=255*rand(size(index));
    end
    index=find(ran>=(1-r/2));
    ind(index)=1;
    if type=='sp'
        nimg(index)=255; % salt noise
    elseif type=='rd'
        nimg(index)=255*rand(size(index));
    end
    ind=logical(ind); % convert double to logical

    if verbose
        imagesc(nimg); axis image; axis off; colormap(gray);
        disp(['The PSNR of the noised image is ' num2str(psnr(img,nimg))]);
    end
end