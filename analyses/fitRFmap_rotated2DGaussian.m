function [params,rsquare] = fitRFmap_rotated2DGaussian(xdata,resp)

% usage: [params,rsquare] = fitRFmap_rotated2DGaussian(xdata,resp)
% date: 25/06/17
% by: Christopher Henry
% purpose: fits a circular 2D gaussian profile to RF data
%
% input: xdata: a Nx2 matrix (first column is xposition, second column is
%           yposition)
%        resp: a Nx1 vector (response measures -- here just mean response
%           for each stimulus position)
%
% output: params: a 1x7 vector [x0 y0 Amp sd_x sd_y theta baseline]
%       [x0 y0 are RF center, Amp is amplitude, sd is scale, theta is
%       rotation, baseline is spontaneous]
%       


%set initial parameter guesses 
imax = find(resp==max(resp(:))); %find the peak response
x0_est = xdata(imax,1); %estimate initial_x_center as x coordinate of the peak
y0_est = xdata(imax,2); %estimate initial_y_center as y coordinate of the peak
baseline_est = min(resp(:)); %estimate initial baseline response as the minimum response
A_est = max(resp(:))-min(resp(:)); %estimate initial amplitude as peak minus minimum
x_unique = unique(xdata(:,1));
y_unique = unique(xdata(:,2));
sigmax_est = abs(x_unique(2) - x_unique(1)); %start with sigma_x as the distance between the first two sorted x coordinates
sigmay_est = abs(y_unique(2) - y_unique(1)); %start with sigma_y as the distance between the first two sorted y coordinates
theta_est = 0; %start with theta = 0

x0 = [x0_est y0_est A_est sigmax_est sigmay_est theta_est baseline_est]; %set initial parameters
xlb = [min(x_unique) min(y_unique) A_est/10 0.01 0.01 0 0]; %set lower bounds
xub = [max(x_unique) max(y_unique) A_est*4 abs(diff(x_unique([1 end]))) abs(diff(y_unique([1 end]))) 359.999 max(resp(:))]; %set upper bounds

    
options = optimset('lsqcurvefit');
options.MaxFunEvals = 1e7;
options.Display = 'off';

[params, errN, err] = lsqcurvefit('gaussian2D', x0, xdata, resp, xlb, xub, options);

[r,p]=corrcoef(resp,gaussian2D(params,xdata));
rsquare=r(1,2).^2;
