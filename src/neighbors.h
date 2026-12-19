/*
-----------------------------------------------------------------------------
    File: neighbors.h
    Purpose: Declare dense and sparse neighborhood representations
    Author: Steffen Maletz
    Last modified: 2026-12-17
-----------------------------------------------------------------------------
*/

#ifndef NEIGHBORS_H
#define NEIGHBORS_H

/*
    Abstract base class for different types of Neighborhood structures
    Defines the interface for multiplying vectors with spatial weight matrices
    Attributes:
      * max_order: Maximum order of neighborhood matrices stored
      * is_empty: Boolean indicating whether no neighborhood structure is used
    Methods:
      * multiply_with_x: Multiplies the spatial weight matrix of given order with matrix x
      * multiply_param_with_x: Multiplies the spatial weight matrix corresponding to given parameter index with matrix x
      * set_parameter_matrices: Sets the spatial weight matrices according to given parameter matrix
      * share_weights: Creates a neighborhood for another term with the same base weights
      * create: Static factory method to create Neighborhood instances based on R list input
      * create_neighbor: Static factory method to create individual Neighborhood instances for AR, MA, or covariate effects
*/


class Neighborhood {
    private:
    static std::size_t count_nonzero(const SEXP obj);
    protected:
    const unsigned int max_order;
    const bool is_empty;
    public:
    // Destroy the Neighborhood object.
    virtual ~Neighborhood() = default;
    // Record the maximum spatial order `max_order` and whether the neighborhood is `empty`.
    Neighborhood(const unsigned int &max_order, const bool &empty) : max_order(max_order), is_empty(empty) {};
    virtual arma::mat multiply_with_x(const int &order, const arma::mat &x) const = 0;
    virtual arma::mat multiply_param_with_x(const int &index, const arma::mat &x) const = 0;
    virtual void set_parameter_matrices(const arma::mat &param) = 0;
    virtual Neighborhood* share_weights() const = 0;
    static Neighborhood* create(const Rcpp::List &wlist, const double &sparsity_threshold, const bool &use_sparsity);
    static Neighborhood* create_neighbor(const unsigned int &param_count, const Rcpp::Nullable<Rcpp::List>& wlist, const Neighborhood* fallback, const unsigned int &dim, const double &sparsity_threshold, const bool &use_sparsity);
    static unsigned int get_matrix_dim(const SEXP obj);
};

/*
    Dense Neighborhood class
    Stores the spatial weight matrices as dense matrices (arma::mat)
*/

class DenseNeighborhood : public Neighborhood {
    private:
    std::shared_ptr<const arma::cube> wlist;
    arma::cube param_matrices;
    unsigned int dim;

    // Share the unweighted dense matrices from `source`.
    DenseNeighborhood(const DenseNeighborhood &source)
        : Neighborhood(source.max_order, source.is_empty), wlist(source.wlist), dim(source.dim) {}

    // Convert the R matrix `obj` to a dense Armadillo matrix.
    static arma::mat as_dense_mat(const SEXP obj)
    {
        if (Rf_isS4(obj)) {
            // Sparse matrix (dgCMatrix) is an S4 object
            Rcpp::S4 mat(obj);
            if (!mat.is("dgCMatrix")) {
                Rcpp::stop("Sparse matrices must be of class 'dgCMatrix'.");
            }
            return arma::mat(Rcpp::as<arma::sp_mat>(mat));
        }
        return Rcpp::as<arma::mat>(obj);
    };
    public:
    // Store the spatial weight matrices in R list `W` as dense matrices.
    DenseNeighborhood(const Rcpp::List &W) : Neighborhood(W.size(), false)
    {
        arma::mat first = as_dense_mat(W[0]);
        dim = first.n_rows;
        auto weights = std::make_shared<arma::cube>(dim, dim, W.size());
        weights->slice(0) = first;
        for (int i = 1; i < W.size(); i++) {
            weights->slice(i) = as_dense_mat(W[i]);
        }
        wlist = std::move(weights);
    };
    // Construct an empty dense neighborhood for `dim` locations.
    DenseNeighborhood(const unsigned int &dim) : Neighborhood(0, true), dim(dim) {};
    // Return a dense neighborhood that shares the base weights.
    Neighborhood* share_weights() const override
    {
        return new DenseNeighborhood(*this);
    };
    // Destroy the DenseNeighborhood object.
    ~DenseNeighborhood() = default;
    arma::mat multiply_with_x(const int &order, const arma::mat &x) const override;
    void set_parameter_matrices(const arma::mat &param) override;
    arma::mat multiply_param_with_x(const int &index, const arma::mat &x) const override;
};


/*
    Sparse Neighborhood class
    Stores the spatial weight matrices as sparse matrices (arma::sp_mat)
*/

class SparseNeighborhood : public Neighborhood {
    private:
    std::shared_ptr<const arma::field<arma::sp_mat>> wlist;
    arma::field<arma::sp_mat> param_matrices;
    unsigned int dim;
    arma::vec param;

    // Share the unweighted sparse matrices from `source`.
    SparseNeighborhood(const SparseNeighborhood &source)
        : Neighborhood(source.max_order, source.is_empty), wlist(source.wlist), dim(source.dim) {}

    // Helper function to allow both dgCMatrix and dense matrices as input
    // `obj` is an R weight matrix, returned as a sparse Armadillo matrix.
    static arma::sp_mat as_sp_mat(const SEXP obj)
    {
        if (Rf_isS4(obj)) 
        {
            // dgCMatrix is an S4 object
            Rcpp::S4 mat(obj);
            /*
            if (!mat.is("dgCMatrix")) {
                Rcpp::stop("Sparse matrices must be of class 'dgCMatrix'.");
            }
            */
            return Rcpp::as<arma::sp_mat>(mat);
        }
        // Otherwise the matrix is dense
        arma::mat dense = Rcpp::as<arma::mat>(obj);
        return arma::sp_mat(dense);
    };

    public:
    // Store the spatial weight matrices in R list `W` as sparse matrices.
    SparseNeighborhood(const Rcpp::List &W) : Neighborhood(W.size(), false)
    {
        auto weights = std::make_shared<arma::field<arma::sp_mat>>(W.size());
        for(int i = 0; i < W.size(); i++)
        {
            (*weights)(i) = as_sp_mat(W[i]);
        }
        dim = (*weights)(0).n_rows;
        wlist = std::move(weights);
    };
    // Construct an empty sparse neighborhood for `dim` locations.
    SparseNeighborhood(const unsigned int &dim) : Neighborhood(0, true), dim(dim) {};
    // Return a sparse neighborhood that shares the base weights.
    Neighborhood* share_weights() const override
    {
        return new SparseNeighborhood(*this);
    };
    // Destroy the SparseNeighborhood object.
    ~SparseNeighborhood() = default;
    arma::mat multiply_with_x(const int &order, const arma::mat &x) const override;
    void set_parameter_matrices(const arma::mat &param) override;
    arma::mat multiply_param_with_x(const int &index, const arma::mat &x) const override;
};

#endif
