# A JavaScript class for sequential importance sampling

This is based on the R-version https://github.com/joanpaa/SequentialImportanceSampling/

This ships with my minimal stats math library, the development version of which can be found from https://github.com/joanpaak/JSStats

## Quick start

There are two classes that are defined in the .js file: Matrix and SIS. The class SIS is the actual importance sampling algorithm while Matrix is a helper class: posterior samples and data are handled as matrices -- a data structure that is missing from base JavaScript. 

For istantiating the SIS class you will have to define three functions:
- drawFromPrior
	- This fuction has to return an IID sample from the posterior as a Matrix, each column corresponding to a parameter of the model. Has a single argument, n, which is the number of samples to draw.
- prior
	- This function takes a Matrix of posterior samples as an argument and returns an array of posterior probabilities for the samples. Length of the returned array has to match the humber of rows in the matrix containing the samples.
- likelihood
	- Takes a SINGLE observation and a Matrix of posterior samples as an argument. Returns the likelihood of the observation as an array, each element corresponding to a row in the matrix of posterior samples.

In addition to these functions, you have to define nParticles.

The aforementioned functions as well as the variable nParticles live inside an object.

For example, this is how one would set up a simple binomial model:

```
function drawFromPrior(n) {
    let x = Stats.rbeta(n, 3, 3);

    let theta = new Matrix({ ncol: 1, nrow: n });
    theta.setCol(0, x);

    return theta;
}

function prior(theta){
    let ptheta = new Array(theta.nrow);

    for(let i = 0; i < theta.nrow; i++){
        ptheta[i] = Stats.dbeta(theta.getRow(i), 3, 3); 
    }

    return ptheta;
}

function likelihood(y, theta){
    let lh = new Array(theta.nrow);

    for(let i = 0; i < theta.nrow; i++){
        lh[i] = Stats.dbernoulli(y, theta.getRow(i));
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
```

Observations are added by using the method addObservation which takes a _single observation vector_ as an argument; note that this indeed is a _row_ from a matrix of observations. In the case of the binomial model, if one would've observed failure, success and failure, these observatins would be added to the model sequentially, like this:

```
sis.addObservation([0]);
sis.addObservation([1]);
sis.addObservation([0]);
```

## Example models

### Binomial model

The same as the example in quick start:

```
y ~ Bernoulli(p)
p ~ Beta(3, 3)
```

### Binomial model with Jacobian

Same as the binomial model example but  the samples are using the logistic function, which makes it necessary to add the Jacobian to calculations of prior densities:

```
y ~ Bernoulli(p)
plogis(p) ~ Beta(3, 3)
```

### Categorical model

A categorical model:

```
y ~ categorical()
theta ~ dirichlet([1, 2, 3])
```

Non-linear transformation are used for the parameters and these transformed parameters are given priors so, once again, this is an example of how to implement Jacobian adjustments in more complex situation (compared to the binomian example).
