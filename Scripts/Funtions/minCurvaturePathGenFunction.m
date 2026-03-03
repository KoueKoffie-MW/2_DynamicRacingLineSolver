%% Data form

% INPUT DATA
% first point is repeated
% track data form = [centers,outerBounds,innerBounds]
% name = 'name_of_track'

% OUTPUT DATA
% trajSP - [x-coordinate of traj y-coordinate of traj]
% trackData - [x-ref y-ref xin yin xout yout]

function [trajMCP, trackData, xinb,yinb,aYaw_opt] = minCurvaturePathGenFunction...
    (centers,outerBounds,innerBounds,name, offset1,offset2,KMZ_direction,Track_direction)
%% Processing  track data
N_orig = length(centers(:,1));

centers = [centers; centers(2:end,1:end); centers(2:end,1:end)];
outerBounds = [outerBounds; outerBounds(2:end,1:end); outerBounds(2:end,1:end)];
innerBounds = [innerBounds; innerBounds(2:end,1:end); innerBounds(2:end,1:end)];

% interpolate data to get finer curve with equal distances between each segment

% higher no. of segments causes trajectory to follow the reference line
% nseg = 1500/10;
xt = centers(:,1);
yt = centers(:,2);

% normal direction for each vertex
dx = gradient(xt);
dy = gradient(yt);
dL = hypot(dx,dy);

% offset curve - anonymous function
xoff = @(a) -a*dy./dL + xt;
yoff = @(a)  a*dx./dL + yt;

% The calling function already provides exactly calculated perpendicular bounds.
% Assign them directly instead of recalculating based on hardcoded assumptions.
xinb = innerBounds(:,1)';
yinb = innerBounds(:,2)';

xoutb = outerBounds(:,1)';
youtb = outerBounds(:,2)';

% form delta matrices
xoutb = xoutb';
youtb = youtb';
xinb = xinb';
yinb = yinb';
delx = xoutb - xinb;
dely = youtb - yinb;
n = numel(delx);
% figure
% hold on
% for i=2:n-1
% plot([xinb(i) xoutb(i)], [yinb(i) youtb(i)],'color','green','linew',1)
% end
% plot(xinb,yinb,'linew',1,'Color',[75 0 130]/256) % inner - indego
% plot(xoutb,youtb,'linew',1,'Color',[255 165 0]/256) % outer - orange
% plot(centers(:,1),centers(:,2),'linew',1,'Color',[184 194 93]/256) % center - celery
% axis equal
% hold off
% xlabel('x(m)','fontweight','bold','fontsize',14)
% ylabel('y(m)','fontweight','bold','fontsize',14)
% title(sprintf(name,'%s - Checking the perpendicularity from centerline to Inner/Outer Bound'),'fontsize',16)


trackData = [xt yt xinb yinb xoutb youtb];

%% Matrix Definition 

% number of segments
% n = numel(delx);

% preallocation
H = zeros(n);
B = zeros(size(delx)).';

% formation of H matrix (nxn)
for i=2:n-1
    
    % first row
    H(i-1,i-1) = H(i-1,i-1) + delx(i-1)^2         + dely(i-1)^2;
    H(i-1,i)   = H(i-1,i)   - 2*delx(i-1)*delx(i) - 2*dely(i-1)*dely(i);
    H(i-1,i+1) = H(i-1,i+1) + delx(i-1)*delx(i+1) + dely(i-1)*dely(i+1);
    
    %second row
    H(i,i-1)   = H(i,i-1)   - 2*delx(i-1)*delx(i) - 2*dely(i-1)*dely(i);
    H(i,i)     = H(i,i )    + 4*delx(i)^2         + 4*dely(i)^2;
    H(i,i+1)   = H(i,i+1)   - 2*delx(i)*delx(i+1) - 2*dely(i)*dely(i+1);
    
    % third row
    H(i+1,i-1) = H(i+1,i-1) + delx(i-1)*delx(i+1) + dely(i-1)*dely(i+1);
    H(i+1,i)   = H(i+1,i)   - 2*delx(i)*delx(i+1) - 2*dely(i)*dely(i+1);
    H(i+1,i+1) = H(i+1,i+1) + delx(i+1)^2         + dely(i+1)^2;
    
end

% formation of B matrix (1xn)
for i=2:n-1
    
    B(1,i-1) = B(1,i-1) + 2*(xinb(i+1)+xinb(i-1)-2*xinb(i))*delx(i-1) + 2*(yinb(i+1)+yinb(i-1)-2*yinb(i))*dely(i-1);
    B(1,i)   = B(1,i) - 4*(xinb(i+1)+xinb(i-1)-2*xinb(i))*delx(i) - 4*(yinb(i+1)+yinb(i-1)-2*yinb(i))*dely(i);
    B(1,i+1) = B(1,i+1) + 2*(xinb(i+1)+xinb(i-1)-2*xinb(i))*delx(i+1) + 2*(yinb(i+1)+yinb(i-1)-2*yinb(i))*dely(i+1);
    
end

% determine track widths at each segment
trackWidths = sqrt(delx.^2 + dely.^2);
% offset1 is [-half_width, half_width]. We use the absolute half-width
vehicleHalfWidth = abs(offset1(1));

% define constraints dynamically so the car never drives off the physical edge
% (Add a tiny 5% extra safety margin on top of the physical dimensions)
marginSpacing = (vehicleHalfWidth ./ trackWidths') + 0.05;

lb = zeros(n,1) + marginSpacing; 
ub = ones(size(lb)) - marginSpacing; 

% Cap constraints to prevent impossible solving if the track is narrower than the car
for idx = 1:n
    if lb(idx) >= 0.5
        lb(idx) = 0.49;
        ub(idx) = 0.51;
    end
end

% if start and end points are the same
Aeq      =   zeros(1,n);
Aeq(1)   =   1;
Aeq(end) =   -1;
beq      =   0;
    
%% Solver

options = optimoptions('quadprog','Display','iter');
[resMCP,fval,exitflag,output] = quadprog(2*H,B',[],[],1*Aeq,1*beq,lb,ub,[],options);

%% Plotting results

% co-ordinates for the resultant curve
xresMCP = zeros(size(xt));
yresMCP = zeros(size(xt));

for i = 1:numel(xt)
    xresMCP(i) = xinb(i)+resMCP(i)*delx(i);
    yresMCP(i) = yinb(i)+resMCP(i)*dely(i);
end

yaw_interval = 1;
% aYaw_opt = unwrap(atan2(circshift(yresMCP,-yaw_interval)-circshift(yresMCP,+yaw_interval),circshift(xresMCP,-yaw_interval)-circshift(xresMCP,+yaw_interval)));
aYaw_opt = (atan2(circshift(yresMCP,-yaw_interval)-circshift(yresMCP,+yaw_interval),circshift(xresMCP,-yaw_interval)-circshift(xresMCP,+yaw_interval)));



xresMCP = xresMCP(N_orig:N_orig*2-1);
yresMCP = yresMCP(N_orig:N_orig*2-1);
trackData = trackData(N_orig:N_orig*2-1);
aYaw_opt = aYaw_opt(N_orig:N_orig*2-1);

% figure
% hold on
% % plot reference line
% plot(xt,yt,'color',[184 194 93]/256,'LineStyle','--') % color code "Celery"
% 
% % plot inner track
% % plot(xin,yin,'Color',[75 0 130]/256)
% plot(xinb,yinb,'Color',[75 0 130]/256,'LineStyle',':')
% 
% %plot outer track
% % plot(xout,yout,'Color',[255 165 0]/256)
% plot(xoutb,youtb,'Color',[255 165 0]/256,'LineStyle',':')
% 
% % plot minimum curvature trajectory
% plot(xresMCP,yresMCP,'color',[43 104 141]/256,'linew',2) % color code "Optimist"
% % plot starting line
% % plot([xin(i) xout(i)], [yin(i) yout(i)],'color','green','linew',3)
% 
% hold off
% axis equal
% xlabel('x(m)','fontweight','bold','fontsize',14)
% ylabel('y(m)','fontweight','bold','fontsize',14)
% title(sprintf(name,'%s - Minimum Curvature Trajectory'),'fontsize',16)

trajMCP = [xresMCP yresMCP];

% yaw_interval = 1;
% % aYaw_opt = unwrap(atan2(circshift(yresMCP,-yaw_interval)-circshift(yresMCP,+yaw_interval),circshift(xresMCP,-yaw_interval)-circshift(xresMCP,+yaw_interval)));
% aYaw_opt = (atan2(circshift(yresMCP,-yaw_interval)-circshift(yresMCP,+yaw_interval),circshift(xresMCP,-yaw_interval)-circshift(xresMCP,+yaw_interval)));

end
