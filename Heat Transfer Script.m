%Joshua Riley
%MATLAB Shape Script 
%Portfolio Project

%first clear all variables and workspace
clear; %clears all current variables 
clc; %clears all current code

%Calculating Critical Diameter to get radius
Load = 100*9.81; %Critical Load Value, units of [N]
E = 1.4e9; %Modulus Value, units of [Pa]
L = 1; %Length Value, units of [m]

%To get the critical diameter, we derived the equation from two equations
%The two equations we derived are the buckling equation and moment of inertia
%Then to get the radius, simply divide the radius by two
%All work to derive the equation for diameter is in the lab report
D =((64*L^2*Load)/(pi^3*E))^(1/4); %Diameter Value, untis of [m]
R = D/2; %Radius Value, untis of [m]

%Print the diameter value
fprintf('Critical diameter D = %.2f mm\n\n', D*1000);

%Now to calculating heat transfer using the explicit method

%Material properties of the item
%Going to need all this for calculating
k = 1.8; %Thermal Conductivity of Air, untis of [W/m-K]
rho = 1040; %Density of material, units of [kg/m^3]
cp = 2000; %Specific Heat capacity at constant pressure, units of [J/kg-K]
alpha = k/(rho*cp); %Thermal Diffusivity, units of [m^2/s]

%Air/fan properties
Pr = 0.71; %Prandtl number, unitless
kofair = 0.024; %Thermal Conductivity of air (this time with fan), units of [W/m-K]
vofair = 1.48e-5; %kinematic viscosity, untis of [m^2/s]
Kq = 0.1; %Fan coefficient, unitless

%Temperature Conditions
Tinitial = 230; %Initial temperature, units of [C]
Tinf = 21; %Ambient temperature, units of [C]

%All the material properties have been defined
%Now to set up the constraints of the explicit method calculations
N = 11; %Number of nodes
dr = R/N; %step size
r = linspace(0, R, N); %Radial locations

%Time settings
Fo = 1/2; %our stability criteria
dt = (Fo*dr^2)/alpha; %time step, units of [s]
TimeFinal = 180; %total time, units of [s]
time = 0:dt:TimeFinal; %time array, units of [s]

%Checking to make sure our Fo value works
FoCheck = (alpha*dt)/dr^2; %formula for Fo
if FoCheck <= Fo
    disp("Fo stability is met")
else
    disp("Fo stability isn't met, recalculate")
end

%Everything has now been set, so now to go about calculating everything
%In this while loop we are going to calculate using the explicit method
%We are going to calculate the temperatures at the Surface, center and Interior Nodes
%The loop will calculate UNTIL the center temperature of 90 degrees is met at 180s
%to find that, we are going to use a while loop

GoalCenterTemp = 90; %Desired center temperature at 180s
RPMestimate = 500; %Initial RPM guess
found = false; %Indicating when it will end

%Now for our while loop
while ~found
    %Calculate velocity, Reynolds number, Nusselt number, and heat transfer coefficient
    %All equations below given in the lab report, reasoning of them can be found in the lab report
    V = (2*Kq*RPMestimate)/pi; %Air velocity
    Re = (V*D)/vofair; %Reynolds number
    Nu = 0.3+(0.62*Re^(1/2)*Pr^(1/3))/((1 + (0.4*Pr)^(2/3))^(1/4))*(1 + (Re/282000)^(5/8))^(4/5); %Nusselt number
    h = (Nu*kofair)/D; %Heat transfer coefficient

    %Reset temperature profile
    T = Tinitial*ones(1,N); %Makes sure our temperature is array is set up from first to final node

    %Initialize temperature storage
    TempArray = zeros(length(time), N); %array to store all our temperatures 

    for n = 1:length(time) %do unitl 180 seconds
        OldT = T;

        %Center node (symmetry condition)
        T(1) = OldT(1) + 2 * alpha * dt / dr^2 * (OldT(2) - OldT(1));

        %Interior nodes
        for i = 2:N-1
            T(i) = OldT(i)+alpha*dt*( ...
                (OldT(i+1)-2*OldT(i)+OldT(i-1))/dr^2 + ...
                (1/r(i))*(OldT(i+1)-OldT(i-1))/(2*dr));
        end

        %Surface node with convective boundary
        T(N) = ((k*OldT(N-1)) + (h*dr*Tinf))/(k+h*dr);

        %Save updated temperatures
        TempArray(n,:) = T;
    end

    %Check center temperature after 180 seconds
    %Makes sure we met the condition for our project
    FinalCenterTemp = TempArray(end,1);

    if FinalCenterTemp <= GoalCenterTemp
        found = true; %stop here if its at 90 degrees
    else
        RPMestimate = RPMestimate + 10; %Increase RPM and retry until its at 90 degrees
    end
end

%Final Results Display
fprintf('Required fan RPM = %d RPM to cool center to 90 degrees in 180 seconds.\n', RPMestimate); %RPMs of fan
fprintf('Calculated heat transfer coefficient h = %.2f W/m^2-K\n', h); %Heat transfer coefficent

TotalTempChange = TempArray(1,1) - TempArray(end,1); %Calculating the change in temperature
fprintf('Total center temperature change (in celsius) after 180 seconds = %.2f\n\n', TotalTempChange); %displates our total change in temperature

%Now we are getting to the last part of the project
%We now want to do some last plots

%First plot will be the Surface Heat Transfer Rate vs. time
As = pi*D*L; %Surface area (side only, cylinder)
QofSurface = h*As*(TempArray(:,N) - Tinf); %Surface heat transfer rate, units of [W]

figure %develops a figure to plot on
plot(time, QofSurface, 'LineWidth', 2) %plotting time and Surface Heat Transfer Rate
xlabel('Time (s)') %x-axis label
ylabel('Surface Heat Transfer Rate (W)') %y-axis label
title('Surface Heat Transfer Rate vs Time') %title of the graph
grid on %turns on the grid

%Second plot will be the RPM vs Heat transfer coefficent
RPMvalues = linspace(500, 2000, 4); %sets up an array of RPM values to calculate
hvalues = zeros(size(RPMvalues)); %makes sure we will have the same amount of h values as we do RPM values

%Using our equations from the lab report: velocity, Reynolds number, Nusselt number, and heat transfer coefficient
%Calculating the heat transfer coefficent for all the different RPM values
for j = 1:length(RPMvalues)
    Vj = (2*Kq*RPMvalues(j))/pi; %velocity
    Rej = (Vj*D)/vofair; %Reynolds
    Nuj = 0.3 + (0.62*Rej^(1/2)*Pr^(1/3)) / ((1+(0.4*Pr)^(2/3))^(1/4)) * (1+(Rej/282000)^(5/8))^(4/5); %Nusselt
    hvalues(j) = (Nuj * kofair) / D; %heat transfer coefficient 
end

figure %genarates figure to plot on
plot(RPMvalues, hvalues, 'LineWidth', 2) %plots RPM against heat transfer coefficent 
xlabel('Fan RPM') %x-axis label
ylabel('Heat Transfer Coefficient (W/m²-K)') %y-axis label
title('Heat Transfer Coefficient vs Fan RPM') %title of the graph
grid on %turns on the grid for the chart

%TimeIncrements
TimeIncrements = [0 30 60 90 120 150 180]; %time increments, every thirty seconds
indices = round(TimeIncrements / dt) + 1; %the indices between each increment

%Ensure indices don't go beyond the length of the array
indices = min(indices, length(time)); %keeps it within bounds

figure %generates figure to plot on
hold on %we are going to plot one line per time increment, making sure it all stays on the same plot
for i = 1:length(indices) %Loop over each index in indices
    idx = indices(i); %Get the actual time index
    plot(r, TempArray(idx,:), 'DisplayName', sprintf('t = %.0f sec', TimeIncrements(i))) %time increments to label
end
xlabel('Radius (m)') %x-axis label
ylabel('Temperature (°C)') %y-axis label
title('Temperature Distribution at 30 second increments') %title of the graph
legend('show') %shows the legends
grid on %turns on the grid