/**
 * Categorical model in which...
 * 
 *   y ~ categorical(theta)
 *   theta ~ dirichlet([1, 2, 3])
 * 
 * ...but the trick is that non-linear transformations are
 * used for theta (see details in the code).
 */


/**
 * Transforms a vector on the unconstrained scale into
 * a unit simplex. Note that this increases the length of
 * the vector by one.
 * 
 * Returns object where theta is the unit vector and 
 * j is the jacobian of the transform.
 * @param {Array} y 
 * @returns {Object}
 */
function transformToUnitVector(y){
    let x = Array.from(y);
    let J = 1;
    let K = x.length + 1;
    let p = new Array(K).fill(0);

    for(let i = 1; i < K - 1; i++){
        x[i] = Math.exp(x[i]);
        x[i] = x[i-1] + x[i];
    }

    p[0] = Stats.plogis(x[0], 0, 1);
    p[K-1] = 1.0 - Stats.plogis(x[K - 2], 0, 1);
    
    for(let i = 1; i < K - 1; i++){
        p[i] = Stats.plogis(x[i], 0, 1) - Stats.plogis(x[i-1], 0, 1);
    }

    J = J * 1 * Stats.dlogis(x[0], 0, 1);

    for(let i = 1; i < x.length; i++){
        J *= Math.exp(x[i]) * Stats.dlogis(x[i], 0, 1);
    }

    return {
        theta : p,
        J : J
    };
}

/**
 * Transforms the unit simplex x onto unconstrained scale.
 * @param {Array} x 
 * @returns Arry on unconstrained scale
 */
function inverseTransform(x){
    let k = x.length - 1;
    let q = new Array(x.length);
    let x_ = new Array(x.length - 1);

    q[0] = x[0]
    for(let i = 1; i < x.length; i++){
        q[i] = q[i-1] + x[i];
    }
    
    for(let i = 0; i < q.length - 1; i++){
        q[i] = q[i] / q[q.length - 1];
        q[i] = Stats.qlogis(q[i], 0, 1);
    }
    
    x_[0] = q[0];
    for(let i = 1; i < x_.length; i++){
        x_[i] = Math.log(q[i] - q[i-1]);
    }
    
    return x_;
}

function drawFromPrior(n){
    let theta = Stats.rdirichlet(n, [1, 2, 3]);
    let thetaUncostrained = new Matrix(
        {
            nrow : n,
            ncol : 2
        }
    );

    for(let i = 0; i < n; i++){
        thetaUncostrained.setRow(i, 
            inverseTransform(theta[i])
        );
    }

    return thetaUncostrained;
}

function prior(theta){
    let p = new Array(theta.nrow);

    for(let i = 0; i < theta.nrow; i++){
        let tr = transformToUnitVector(theta.getRow(i));
        p[i] = Stats.ddirichlet(
            tr.theta, 
            [1, 2, 3]
        ) * tr.J;
    }

    return p;
}

function likelihood(y, theta){
    let lh = new Array(theta.nrow);

    for(let i = 0; i < theta.nrow; i++){
        lh[i] = Stats.dcategorical(y[0], 
            transformToUnitVector(theta.getRow(i)).theta
        );
    }

    return lh;
}

let sis = new SIS(
    {
        drawFromPrior : drawFromPrior,
        prior : prior,
        likelihood : likelihood,
        nParticles : 1000
    }
);

let genTheta = Stats.rdirichlet(1, [1, 2, 3])[0];
let n = 100;
let y;

for(let i = 0; i < n; i++){
    y = Stats.rcategorical(1, genTheta);
    sis.addObservation(y);
}

console.log(`Generating theta: ${genTheta}`);
console.log(`Posterior mean: ${transformToUnitVector(sis.getMarginalMus()).theta}`);
