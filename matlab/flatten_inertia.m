function P = flatten_inertia(I)
%FLATTEN_INERTIA Flatten a symmetric 3x3 inertia tensor into a 6x1 vector
% Order: [I11; I22; I33; I12; I13; I23]

    P = [
        I(1,1)
        I(2,2)
        I(3,3)
        I(1,2)
        I(1,3)
        I(2,3)
    ];
end