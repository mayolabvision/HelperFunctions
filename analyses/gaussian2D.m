function output = gaussian2D(params,xy)
% usage: [output] = gaussian2D(params,xy)
% date: 25/06/16
% by: Christopher Henry
% purpose: generates a 2D gaussian plot, given x,y and params
%
% input: xy - a Nx2 matrix (each row is x,y value pair)
%        params - a vector of parameters: [x0, y0, A, sigma_x, sigma_y, theta, baseline]
%                   where A is amplitude, x0,y0 is the center, theta is
%                   rotation (in deg) and sigma_x,sigma_y are the standard
%                   deviations

x0 = params(1);
y0 = params(2);
A = params(3);
sigma_x = params(4);
sigma_y = params(5);
theta = params(6);
baseline = params(7);

x = xy(:,1); y = xy(:,2);

theta = theta*(pi/180); %convert to radians
a_const = ((cos(theta))^2)/(2*sigma_x^2) + ((sin(theta))^2)/(2*sigma_y^2);
b_const = -(sin(2*theta))/(4*sigma_x^2) + sin(2*theta)/(4*sigma_y^2);
c_const = ((sin(theta))^2)/(2*sigma_x^2) + ((cos(theta))^2)/(2*sigma_y^2);

output = A*exp(-(a_const*((x-x0).^2) + 2*b_const*(x-x0).*(y-y0) + c_const*((y-y0).^2))) + baseline;
