function CAH_extractRFs_mayolab(filename, filepath)

%% LOAD THE DATA FILE


curr_dir = pwd;
cd(filepath)

timestart = clock;

disp(['loading file: ' filename])
load(filename);
disp(['file loaded.']);

sess_name = S.sess_name;
disp(['session name: ' sess_name]);


%% do some stuff up front to make this file look like earlier files (which have drifts in how things are formatted, labelled, etc)

if ~isfield(S.rfmp1,'data')
    S.rfmp1.data = S.rfmp1.tbl
    % S.rfmp1.data = S.sv20ofluA9150_unit03.tbl; TEST LINE FOR SHAWN SC FILE; JAN 19 2026
end
if size(S.rfmp1.data,1)==0
    error('data table is empty. 0 rows. likely a session of shaking.')
end

varnames = S.rfmp1.data.Properties.VariableNames;
for jj = 1:numel(varnames)
    if ~isempty(strmatch('spiketimes_1', varnames{jj}, 'exact')) 
        S.rfmp1.data.Properties.VariableNames{'spiketimes_1'} = 'spiketimes_imec0';
    elseif ~isempty(strmatch('spiketimes_2', varnames{jj}, 'exact')) 
        S.rfmp1.data.Properties.VariableNames{'spiketimes_2'} = 'spiketimes_imec1';
    end
end



%% SCRIPT TO EXTRACT RF INFO FROM DATA TABLE (USING RELATIVE SPIKE TIMES STORED IN 'spiketimes_imec1' in S.rfmp1.data)

%GET STIMULUS info
T = S.rfmp1.data;
all_stimuli = [];
%get all unique conditions
for rr = 1:size(T,1) %loop over rows of the table
    if isnan(T{rr,'BROKE_FIX'}) && (T{rr,'result'}=='CORRECT') %if no broken fixation and trial is labelled 'CORRECT' (e.g. not IGNORED or BROKE_FIX)
        stims = T{rr,'conditions'}{1};%pull stimuli
        for ss = 1:size(stims,1) %loop over stimuli
            all_stimuli = [all_stimuli; stims{ss,1}]; %concatenate stimuli
        end
    end
end

unique_xvals = unique(all_stimuli(:,1));
unique_yvals = unique(all_stimuli(:,2));
[Xgrid,Ygrid] = meshgrid(unique_xvals, flipdim(unique_yvals,1)); %grids that represent X and Y coordinates on screen

% collect addresses of where each stimulus occurs (registered to the Xgrid,Ygrid matrices)
Tstimloc = cell(size(Xgrid)); %make empty cell array to store matrix of data table locations for these corresponding stimuli [[trial epochidx]; ...]

for rr = 1:size(T,1) %loop over trials
    if isnan(T{rr,'BROKE_FIX'}) && (T{rr,'result'}=='CORRECT') %if no broken fixation and trial is labelled 'CORRECT' (e.g. not IGNORED or BROKE_FIX)
        stims = T{rr,'conditions'}{1};%pull stimuli
        for ss = 1:size(stims,1) %loop over stimuli
            thisstim = stims{ss,1}; %pull this stimulus
            [idxRow,idxCol] = find((Xgrid==thisstim(1)) & (Ygrid==thisstim(2))); %find where this stimulus sits in the stim grid matrices
            
            locations_so_far = Tstimloc{idxRow, idxCol}; %pull the stimulus locations for this stimulus we've stored up to now
            updated_locations = [locations_so_far; [rr ss]]; %append the current ROW and EPOCH to the location list
            Tstimloc{idxRow, idxCol} = updated_locations;
        end
    end
    
end

%set time bin offsets (from STIM_ON time)
twin=50; %time bin window (in ms) to count spikes over
offsets(:,1) = [0:10:250]';
offsets(:,2) = offsets(:,1)+twin;


% Build up RF maps and store for each probe
IMEC0 = [];

imec_str = 'spiketimes_imec0'; %define the probe data to pull spikes from
n_units = size(T{1,imec_str}{1},2) %get number N of units

parfor uu = 1:n_units %loop over units
    disp(['mapping unit ' num2str(uu) '/' num2str(n_units)])
    tic
    avg_rf_map = nan(size(Xgrid,1), size(Xgrid,2), size(offsets,1)); %will store average spike counts [Xpos x Ypos X Timebin]
    rf_map_cell = cell(size(Xgrid,1), size(Xgrid,2), size(offsets,1)); %will store spike counts for each presentation in a cell array
    
    for rr=1:size(Tstimloc,1) %rows in the location matrix
        for cc=1:size(Tstimloc,2) %columns in the location matrix
            %disp(['XY = [' num2str(Xgrid(rr,cc)) ',' num2str(Ygrid(rr,cc)) ']'])
            
            locations = Tstimloc{rr,cc};
            for ll = 1:size(locations,1) %loop over locations (aka data address of each stim presentation)
                thisloc = locations(ll,:); %location is [trialnum epochnum]
                stim_on = T{thisloc(1),'STIM_ON'}{1}(thisloc(2)); %relative time of stimulus on in the trial (in milliseconds)
                trialspikes = round(T{thisloc(1),imec_str}{1}{1,uu}); %relative spike times for this neuron on this trial (in milliseconds)
                
                for oo = 1:size(offsets,1) %loop over time bins to consider
                   spike_rng = stim_on + offsets(oo,:); % sets relative time window to count spikes in
                   spike_ct = sum(trialspikes>=spike_rng(1) & trialspikes<spike_rng(2));
                   
                   previous_counts = rf_map_cell{rr,cc,oo};
                   new_counts = [previous_counts; spike_ct];
                   rf_map_cell{rr,cc,oo} = new_counts;
                   
                end
                
            end
        end
    end
    
    avg_rf_map = cellfun(@nanmean, rf_map_cell);
    avg_rf_map = avg_rf_map*(1000/twin); %convert avg rf map to Hz firing rates
    
   % IMEC0.unit(uu).avg_rf_map = avg_rf_map; % ORIG CAH LINE
   % IMEC0.unit(uu).rf_map_cell = rf_map_cell;   

    IMEC0_unit_avg_rf_map(uu) = {avg_rf_map}; % JPM TEST LINE FOR PARFOR
    IMEC0_unit_rf_map_cell(uu) = {rf_map_cell}; % JPM TEST LINE FOR PARFOR

    toc
    
end

for uu = 1:n_units
    IMEC0.unit(uu).avg_rf_map = IMEC0_unit_avg_rf_map{uu};
    IMEC0.unit(uu).rf_map_cell = IMEC0_unit_rf_map_cell{uu};
end


% Build up RF maps and store for each probe
IMEC1 = [];

imec_str = 'spiketimes_imec1'; %define the probe data to pull spikes from
n_units = size(T{1,imec_str}{1},2) %get number N of units

parfor uu = 1:n_units %loop over units
    disp(['mapping unit ' num2str(uu) '/' num2str(n_units)])
    tic
    avg_rf_map = nan(size(Xgrid,1), size(Xgrid,2), size(offsets,1)); %will store average spike counts [Xpos x Ypos X Timebin]
    rf_map_cell = cell(size(Xgrid,1), size(Xgrid,2), size(offsets,1)); %will store spike counts for each presentation in a cell array
    
    for rr=1:size(Tstimloc,1) %rows in the location matrix
        for cc=1:size(Tstimloc,2) %columns in the location matrix
            %disp(['XY = [' num2str(Xgrid(rr,cc)) ',' num2str(Ygrid(rr,cc)) ']'])
            
            locations = Tstimloc{rr,cc};
            for ll = 1:size(locations,1) %loop over locations (aka data address of each stim presentation)
                thisloc = locations(ll,:); %location is [trialnum epochnum]
                stim_on = T{thisloc(1),'STIM_ON'}{1}(thisloc(2)); %relative time of stimulus on in the trial (in milliseconds)
                trialspikes = round(T{thisloc(1),imec_str}{1}{1,uu}); %relative spike times for this neuron on this trial (in milliseconds)
                
                for oo = 1:size(offsets,1) %loop over time bins to consider
                   spike_rng = stim_on + offsets(oo,:); % sets relative time window to count spikes in
                   spike_ct = sum(trialspikes>=spike_rng(1) & trialspikes<spike_rng(2));
                   
                   previous_counts = rf_map_cell{rr,cc,oo};
                   new_counts = [previous_counts; spike_ct];
                   rf_map_cell{rr,cc,oo} = new_counts;
                   
                end
                
            end
        end
    end
    
    avg_rf_map = cellfun(@nanmean, rf_map_cell);
    avg_rf_map = avg_rf_map*(1000/twin); %convert avg rf map to Hz firing rates
    
%     IMEC1.unit(uu).avg_rf_map = avg_rf_map;
%     IMEC1.unit(uu).rf_map_cell = rf_map_cell;   

    IMEC1_unit_avg_rf_map(uu) = {avg_rf_map}; % JPM TEST LINE FOR PARFOR
    IMEC1_unit_rf_map_cell(uu) = {rf_map_cell}; % JPM TEST LINE FOR PARFOR

    toc
    
end

for uu = 1:n_units
    IMEC1.unit(uu).avg_rf_map = IMEC1_unit_avg_rf_map{uu};
    IMEC1.unit(uu).rf_map_cell = IMEC1_unit_rf_map_cell{uu};
end






%% CODE for FITTING

disp(' '); disp(' '); disp('Fitting IMEC0 data')
imec_num=0;
XY = [Xgrid(:) Ygrid(:)];
eval(['n_units = size(IMEC' num2str(imec_num) '.unit,2);']);
for uu = 1:n_units
    try
        disp(['IMEC' num2str(imec_num) ' unit ' num2str(uu)])
        eval(['thisRF = IMEC' num2str(imec_num) '.unit(uu).avg_rf_map;']);
        spatial_var = nan(1,26);
        for tt = 1:26
            thisslice = thisRF(:,:,tt); spatial_var(1,tt) = var(thisslice(:));
        end
        idx_peak = find(spatial_var==max(spatial_var)); %find peak of spatial variance plot over time
        idx_rng = (idx_peak-2):1:(idx_peak+2);
        idx_rng = idx_rng(idx_rng>=1); idx_rng = idx_rng(idx_rng<=26); %keep within range
        RFpeak = squeeze(mean(thisRF(:,:,idx_rng),3));
        baseline = thisRF(:,:,1:3); baseline_mu = nanmean(baseline(:)); baseline_sd = nanstd(baseline(:));
        
        eval(['IMEC' num2str(imec_num) '.unit(uu).fit.idx_rng = idx_rng;']);
        eval(['IMEC' num2str(imec_num) '.unit(uu).fit.spatial_var = spatial_var;']);
        eval(['IMEC' num2str(imec_num) '.unit(uu).fit.RFpeak = RFpeak;']);
        eval(['IMEC' num2str(imec_num) '.unit(uu).fit.spatial_var_ratio = max(spatial_var)/nanmean(spatial_var(1:2));']);
        eval(['IMEC' num2str(imec_num) '.unit(uu).fit.RFpeak_SNR = (max(RFpeak(:))-baseline_mu)/baseline_sd;']);
        eval(['IMEC' num2str(imec_num) '.unit(uu).fit.baseline_mu = baseline_mu;']);
        eval(['IMEC' num2str(imec_num) '.unit(uu).fit.baseline_sd = baseline_sd;']);
        
        [params,rsquare] = fitRFmap_rotated2DGaussian(XY,RFpeak(:));
        RFfit = gaussian2D(params, XY); RFfit = reshape(RFfit, 12, 12);
        eval(['IMEC' num2str(imec_num) '.unit(uu).fit.params = params;']);
        eval(['IMEC' num2str(imec_num) '.unit(uu).fit.rsquare = rsquare;']);
        eval(['IMEC' num2str(imec_num) '.unit(uu).fit.RFfit = RFfit;']);
    catch
        disp(['ERROR on unit ' num2str(uu)])
    end
end
disp(' '); disp(' '); disp('Fitting IMEC1 data')
imec_num=1;
XY = [Xgrid(:) Ygrid(:)];
eval(['n_units = size(IMEC' num2str(imec_num) '.unit,2);']);
for uu = 1:n_units
    try
    disp(['IMEC' num2str(imec_num) ' unit ' num2str(uu)])
    eval(['thisRF = IMEC' num2str(imec_num) '.unit(uu).avg_rf_map;']);
    spatial_var = nan(1,26);
    for tt = 1:26
        thisslice = thisRF(:,:,tt); spatial_var(1,tt) = var(thisslice(:));
    end
    idx_peak = find(spatial_var==max(spatial_var)); %find peak of spatial variance plot over time
    idx_rng = (idx_peak-2):1:(idx_peak+2);
    idx_rng = idx_rng(idx_rng>=1); idx_rng = idx_rng(idx_rng<=26); %keep within range
    RFpeak = squeeze(mean(thisRF(:,:,idx_rng),3));
    baseline = thisRF(:,:,1:3); baseline_mu = nanmean(baseline(:)); baseline_sd = nanstd(baseline(:));
    
    eval(['IMEC' num2str(imec_num) '.unit(uu).fit.idx_rng = idx_rng;']);
    eval(['IMEC' num2str(imec_num) '.unit(uu).fit.spatial_var = spatial_var;']);
    eval(['IMEC' num2str(imec_num) '.unit(uu).fit.RFpeak = RFpeak;']);
    eval(['IMEC' num2str(imec_num) '.unit(uu).fit.spatial_var_ratio = max(spatial_var)/nanmean(spatial_var(1:2));']);
    eval(['IMEC' num2str(imec_num) '.unit(uu).fit.RFpeak_SNR = (max(RFpeak(:))-baseline_mu)/baseline_sd;']);
    eval(['IMEC' num2str(imec_num) '.unit(uu).fit.baseline_mu = baseline_mu;']);
    eval(['IMEC' num2str(imec_num) '.unit(uu).fit.baseline_sd = baseline_sd;']);
    
    [params,rsquare] = fitRFmap_rotated2DGaussian(XY,RFpeak(:));
   %  RFfit = gaussian2D(params, XY); RFfit = reshape(RFfit, 12, 12); CAH orig with hard coded 12 x 12 grid
    RFfit = gaussian2D(params, XY); RFfit = reshape(RFfit, size(Xgrid,1), size(Xgrid,2));
    eval(['IMEC' num2str(imec_num) '.unit(uu).fit.params = params;']);
    eval(['IMEC' num2str(imec_num) '.unit(uu).fit.rsquare = rsquare;']);
    eval(['IMEC' num2str(imec_num) '.unit(uu).fit.RFfit = RFfit;']);
    catch
        disp(['ERROR on unit ' num2str(uu)])
    end
end

formatOut = 'yymmdd';
this_datestr = datestr(date, formatOut);
savename = [sess_name '_IMEC_rf_fits_' this_datestr '.mat'];
disp(['saving file as: ' savename])
save(savename, 'IMEC*','T*','XY','X*','Y*')
disp(['file saved.'])


timeend = clock;
disp(['total elapsed time = ' num2str(etime(timeend, timestart)/60) ' minutes']);


cd(curr_dir); %return to original directory















        