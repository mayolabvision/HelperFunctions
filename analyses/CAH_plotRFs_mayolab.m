
function CAH_plotRFs_mayolab(filename, filepath, cutoff_params)

%Usage:  CAH_plotRFs_mayolab(filename, filepath, cutoff_params)
%
% inputs: filename - string containing the .mat file name (saved output from CAH_extractRFs_mayolab.m, e.g. 'kendra_scrappy_0145a_IMEC_rf_fits_251029.mat')
%         filepath - string containing the path of the saved .mat file
%         cutoff_params - vector of the parameters for retaining/discarding
%           units (cutoff_params = [min_spatial_var_ratio, min_peak_SNR,
%           min_r2, min_RF_sd]); if cutoff_params = [], defaults to [2.5 3
%           0.25 1] 
% JPM: "Highly selective visual receptive fields in mouse frontal cortex"
% Lien and Haider 2025 biorxiv paper uses min_r2 of 0.5


%% LOAD THE DATA FILE
curr_dir = pwd;
cd(filepath)
load(filename)

idx_str = strfind(filename,'_IMEC');
save_prefix = filename(1:(idx_str-1)); %save the prefix for writing out files, figures


formatOut = 'yymmdd';
this_datestr = datestr(date, formatOut);
save_prefix = [save_prefix '_RFplot_' this_datestr];


if isempty(cutoff_params) %if no parameters provided for cutoff
    cutoff_params = [2.5 3 0.25 1]; %insert default parameters
    disp('using default cutoff parameters of:');
    disp(cutoff_params);
    
end



%% Loop over all units, pull any with the right criteria, store the normalized_fit_RF, and it's parameters, and the imec/unit#

kept_unit_ct = 1;
xy_vector = -500:1:500;
[XX,YY] = meshgrid(xy_vector,flipdim(xy_vector,2));
thresholds = cutoff_params; %defaults of [2.5 3 0.25 0.5] -- [spatial_var_ratio, peak_SNR, r2, min_RF_sd]

kept_RF = []; kept_RFfit = []; kept_RFfit_highres = [];
kept_RF_imec = []; kept_RF_unit = []; kept_RF_params = []; kept_RF_baseline = [];

for inum = [0 1]
    imec_num = inum;
    eval(['n_units = size(IMEC' num2str(imec_num) '.unit,2);']);
    
    for uu=1:n_units
        eval(['thisunit = IMEC' num2str(imec_num) '.unit(uu);']);
        thismap = thisunit.fit.RFpeak;
        
        if isfield(thisunit.fit,'RFfit')
            if (thisunit.fit.spatial_var_ratio>=thresholds(1)) && (thisunit.fit.spatial_var_ratio<Inf) && (thisunit.fit.RFpeak_SNR>=thresholds(2)) && (thisunit.fit.rsquare>=thresholds(3))
            %if it passes criteria
            
            
                
                sd_min = min(thisunit.fit.params(4:5)); %get smallest RF_sd from fit to sd_x, sd_y
                if sd_min>=thresholds(4) %if smallest RF_sd is greater than the cutoff
                    
                    disp(['unit: IMEC' num2str(imec_num) ' #' num2str(uu) '  satisfies criteria']);
                    
                    kept_RF_imec(kept_unit_ct,1) = imec_num;
                    kept_RF_unit(kept_unit_ct,1) = uu;
                    
                    normRF = thismap-(thisunit.fit.baseline_mu + 2*thisunit.fit.baseline_sd);
                    kept_RF(:,:,kept_unit_ct) = normRF;
                    kept_RF_baseline(kept_unit_ct,1:2) = [thisunit.fit.baseline_mu thisunit.fit.baseline_sd];
                    
                    
                    thismapfit = thisunit.fit.RFfit;
                    normFit = thismapfit-(thisunit.fit.baseline_mu + 2*thisunit.fit.baseline_sd);
                    kept_RFfit(:,:,kept_unit_ct) = normFit;
                    
                    kept_RF_params(kept_unit_ct,:) = thisunit.fit.params;
                    
                    output_highres = gaussian2D(thisunit.fit.params, [XX(:) YY(:)]);
                    output_highres = reshape(output_highres, size(XX));
                    output_highres = output_highres - (thisunit.fit.baseline_mu + 2*thisunit.fit.baseline_sd);
                    kept_RFfit_highres(:,:,kept_unit_ct) = output_highres;
                    
                    kept_unit_ct = kept_unit_ct+1;
                end
            end
            
            
        else %skip this unit as it doesn't meet criteria
        end
        
    end
end

savename = [save_prefix '.mat'];
disp(['saving file as: ' savename])
%save(['kept_', savename], '-v7.3')
disp(['file saved.'])




h=figure;
ax_rng=[-40 40];
axis([ax_rng ax_rng]); axis square; hold on;
h_fill=fill([-40 40 40 -40],[-40 40 40 -40],[.8 .8 .8]);
set(h_fill,'EdgeColor','none');
set(gca,'Color','none');

for ii = 1:size(kept_RF_imec,1) %loop over retained units
    thisimec = kept_RF_imec(ii,1);
    thisparams = kept_RF_params(ii,:);
    if thisimec==0
        h=ellipse(thisparams(4),thisparams(5),-thisparams(6)*(pi/180),thisparams(1),thisparams(2),'r-');
    else
        h=ellipse(thisparams(4),thisparams(5),-thisparams(6)*(pi/180),thisparams(1),thisparams(2),'b-');
    end
    set(h,'LineWidth',1);
end

degree_ticks = [-20 -10 0 10 20];
degree_tick_locations = degree_ticks;

set(gca,'XTick', degree_tick_locations, 'XTickLabel', stringify_vector(degree_ticks));
set(gca,'YTick', degree_tick_locations, 'YTickLabel', stringify_vector(degree_ticks));
xlabel('screen_X (degrees)'); ylabel('screen_Y (degrees)')
title('session: ');
figureFormatCAH;

saveas(h, [save_prefix '.fig'])




