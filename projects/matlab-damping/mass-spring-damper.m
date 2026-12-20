syms b k m

A = [0 1; -k/m -b/m]
%The outputs of A*Y are the time derivatives of our state vector. The state
%vector Y = [x;dx]

%First row says that the derivative of position is velocity. The second row
%tells us that acceleration is equal to (-k*x-b*dx)/m. 


eigenValues = eig(A)
%If we connect this to characterist eq from diff eq, we know that the discriminant
% determines the behavior of our system. 
%If discriminant > 0 , then the system decays with no oscillation
%If discriminant < 0, then the system decays but oscillates
%If the discriminant = 0, then the system is critically dampened and decays the fastest.

bVals = [0 0.5 2*sqrt(20) 20]; %Set of b values to test 


%Observing how b values influence system behavior 
for i = 1:length(bVals)
    
    A_subbed = double(subs(A, [m k b], [2 10 bVals(i)]));
    eigenValues = eig(A_subbed)
    decayRate = abs(real(eigenValues(1)));
    oscillationFreq = abs(imag(eigenValues(1)));
    settlingTime = 4/abs(decayRate);
    fprintf('For b = %.2f, Decay rate = %.2f and Oscillation rate = %.2f. Settling time = %.2f seconds.\n', ...
        bVals(i), decayRate, oscillationFreq, settlingTime);
end

%Based off of the eigenvalues,
% b= 0, the system is un-dampened
% b = 0.5 the system is under-dampened
% b = 2*sqrt20 the system is critically dampened
% b = 20 the system is over-dampened

%Sweeping through b ε [0,20]

numSteps=200;
bVals = linspace(0,20,numSteps);
cGradient = getColorGradient(numSteps);

figure;
hold on;
axis equal;
colormap(cGradient);
clim([min(bVals) max(bVals)]);
cb = colorbar;
cb.Label.String = 'Parameter b';
xlabel('Re');
ylabel('Im');
title('Coloring EigenValues with Parameter b');
xline(0, '--', 'Color', 'white');
yline(0, '--', 'Color', 'white');


for i = 1: length(bVals)
    A = [0 1; -k/m -b/m];
    A_subbed = double(subs(A, [m k b], [2 10 bVals(i)]));
    eigenValues = eig(A_subbed);
    plot(real(eigenValues(1)), imag(eigenValues(1)), 'o','MarkerFaceColor', cGradient(i,:), 'MarkerEdgeColor', 'none', 'MarkerSize', 3);
    plot(real(eigenValues(2)), imag(eigenValues(2)), 'o','MarkerFaceColor', cGradient(i,:), 'MarkerEdgeColor', 'none', 'MarkerSize', 3);

end

%We start with an un-dampened system and as b increases, it means we're increasing the dampening force. The eigenvalues
%gain a real component and are no longer purely complex. Eventually, a large enough b value, yields a strictly real eigenvalue.


% Simulate the un-dampened system (b = 0) vs a dampened system (b = 0.5)
A = [0 1; -k/m -b/m];
time = 0:0.001:30;
y_initial = [0.1;0];

A_noController = double(subs(A, [m k b], [2 10 0]));
[time, yUncontrolled] = ode45(@(t, y) A_noController*y, time, y_initial);

A_subbed = double(subs(A, [m k b], [2 10 0.5]));
[time, y] = ode45(@(t, y) A_subbed*y, time, y_initial);

figure
hold on
plot(time, y(:,1), 'DisplayName', 'Dampened');
plot(time, yUncontrolled(:,1), 'DisplayName', 'Non-dampened');
xlabel('Time (s)');
ylabel('Displacement (m)');
title('Displacement of Mass over Time');
legend show
grid on


%Implementing a PD controller to our model 
syms  b k m kP kD

A = [0 1; (-k-kP)/m (-kD-b)/m];

%The first entry of the last row has kP and the second entry of that row has kD
% kP offers correction based off of the displacement while kD offers
% correction based off of the mass' velocity. These controllers
% forces the system to decay faster by introducing new forcing terms that
% decrease the acceleration of the mass.

%Repeating original methods, now with the controllers 
eigenValues = eig(A)

%kD influences the decay rate.
%Both kP and kD influence the oscillation frequency since both are in the determinant of eig(A).


discriminant = (b+kD)^2-4*m*(k+kP);
kDcrit = solve(discriminant ,kD)
kDcrit = kDcrit(2) %the vector kD crit's first entry is always negative use second entry

kDcritValue = double(subs(kDcrit, [m k b kP], [2 10 0.5 40]))
A_subbed = double(subs(A, [m k b kD kP], [2 10 0.5 kDcritValue 40]));
eigenValues = eig(A_subbed)

%A repeated real root implies that our kD crit value along with the initial values of m k 
% b and kP, our system will decay the fastest.


[time y1] = ode45(@(t,y) A_subbed*y,time,y_initial); %system w/ controllers

figure
hold on
plot(time, y1(:,1), 'r');
plot(time, y(:,1), 'b'); %This is th same as the dampened system from above
legend show;
xlabel('Time (s)');
ylabel('Displacement (m) ');
legend('Controlled', 'Not Controlled');
title('Comparison of Controlled vs Uncontrolled System');
grid on

%The controlled system has no oscillations and decays significantly faster than the
%uncontrolled response which has oscillations and takes longer to settle.


% Provided by course instructor.
function [cGradient] = getColorGradient(numSteps)
c1 = [255, 81, 247]/255;
c2 = [63, 212, 255]/255;
cGradient = [linspace(c1(1), c2(1), numSteps)', ...
linspace(c1(2), c2(2), numSteps)', ...
linspace(c1(3), c2(3), numSteps)'];
end



