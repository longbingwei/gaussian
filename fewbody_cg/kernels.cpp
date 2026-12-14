// SU(4) Gaussian matrix elements in orthonormal Jacobi coordinates.
// See the scalar, linear and pair-projection formulas in docs/CG_FewBody.tex.
// We sum one relative permutation because the operators commute with the
// spatial projector. Python supplies the rotated kets and their weights.
// All matrices omit the same (2*pi)^(3d/2) overlap prefactor.
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

template<int d> using Vector = std::array<double, d>;
template<int d> using Matrix = std::array<Vector<d>, d>;

template<int d>
static Vector<d> multiply(const Matrix<d>& a, const Vector<d>& v) {
    Vector<d> y{};
    for (int i=0; i<d; ++i)
        for (int j=0; j<d; ++j)
            y[i] += a[i][j] * v[j];
    return y;
}

template<int d>
static double dot(const Vector<d>& x, const Vector<d>& y) {
    double value = 0;
    for (int i=0; i<d; ++i) value += x[i]*y[i];
    return value;
}

// LDL^T on a positive definite matrix. The product of diagonal pivots is det.
template<int d>
static double invert(Matrix<d> m, Matrix<d>& inv) {
    Vector<d> reciprocal{};
    double det = 1;
    for (int k=0; k<d; ++k) {
        det *= m[k][k];
        reciprocal[k] = 1 / m[k][k];
        for (int i=k+1; i<d; ++i) {
            m[i][k] *= reciprocal[k];
            for (int j=k+1; j<d; ++j) m[i][j] -= m[i][k]*m[k][j];
        }
    }
    for (int col=0; col<d; ++col) {
        Vector<d> v{};
        v[col] = 1;
        for (int i=col+1; i<d; ++i)
            for (int k=col; k<i; ++k) v[i] -= m[i][k]*v[k];
        for (int i=d-1; i>=0; --i) {
            v[i] *= reciprocal[i];
            for (int j=i+1; j<d; ++j) v[i] -= m[j][i]*v[j];
            inv[i][col] = v[i];
        }
    }
    return det;
}

template<int d>
static double positive_determinant(Matrix<d> m) {
    double det = 1.;
    for (int k=0; k<d; ++k) {
        const double pivot = m[k][k];
        det *= pivot;
        const double reciprocal = 1./pivot;
        for (int i=k+1; i<d; ++i) {
            const double scale = m[i][k]*reciprocal;
            for (int j=k+1; j<=i; ++j) m[i][j] -= scale*m[j][k];
        }
    }
    return det;
}

// For a pair-adapted Gaussian, the normalized pair function has already
// been factored out. Only spectator coordinates enter the overlap.
template<int d>
struct SpectatorGaussian {
    Matrix<d-1> width{};
    Vector<d-1> direction{};
    double prefactor{};
};

template<int d>
static SpectatorGaussian<d> project_pair(
    const Matrix<d>& a, const Vector<d>& u, const Matrix<d>& frame,
    double form_width) {
    // Schur complement after integrating the last coordinate against the
    // normalized pair form factor. Its conditional mean shifts the linear factor.
    const auto& normal = frame[d-1];
    const auto an = multiply<d>(a, normal);
    const double q = dot<d>(normal, an) + form_width;
    const double component = dot<d>(u, normal);
    // Each side carries half the common normalization removed from the overlap.
    const double scale = std::sqrt(2 * form_width) / q;
    SpectatorGaussian<d> result;
    result.prefactor = scale * std::sqrt(scale);
    for (int i=0; i<d-1; ++i) {
        const auto& e = frame[i];
        const double mixed = dot<d>(e, an);
        result.direction[i] = dot<d>(e, u) - component*mixed/q;
        for (int j=0; j<=i; ++j) {
            const double w = dot<d>(e, multiply<d>(a, frame[j]))
                           - mixed*dot<d>(frame[j], an)/q;
            result.width[i][j] = result.width[j][i] = w;
        }
    }
    return result;
}

// Because the separable operator is a projector, its matrix element is the
// overlap of the two pair-projected Gaussians. The pair factor integrates to
// unity. The P-wave term contracts the two linear factors with the inverse
// spectator width, evaluated with cofactors in the three-spectator case.
template<int d>
static void add_pair(const SpectatorGaussian<d>& a, const SpectatorGaussian<d>& b,
                     double weight, double& scalar, double& linear) {
    // For d=1 the pair coordinate is the whole space and the normalized
    // pair projection already carries the full overlap.
    double determinant = 1.0;
    double numerator = 0.0;
    if constexpr (d>1) {
        const double m00 = a.width[0][0]+b.width[0][0];
        determinant = m00;
        if constexpr (d==3 || d==4) {
            const double m11 = a.width[1][1]+b.width[1][1];
            const double m01 = a.width[0][1]+b.width[0][1];
            determinant = m00*m11 - m01*m01;
        }
        if constexpr (d==4) {
            const double m11 = a.width[1][1]+b.width[1][1];
            const double m01 = a.width[0][1]+b.width[0][1];
            const double m02 = a.width[0][2]+b.width[0][2];
            const double m12 = a.width[1][2]+b.width[1][2];
            const double m22 = a.width[2][2]+b.width[2][2];
            const double cof00 = m11*m22-m12*m12;
            const double cof01 = m02*m12-m01*m22;
            const double cof02 = m01*m12-m02*m11;
            const double cof11 = m00*m22-m02*m02;
            const double cof12 = m01*m02-m00*m12;
            const double cof22 = determinant;
            determinant = m00*cof00 + m01*cof01 + m02*cof02;
            const auto& u = a.direction;
            const auto& v = b.direction;
            numerator = u[0]*(cof00*v[0] + cof01*v[1] + cof02*v[2])
                      + u[1]*(cof01*v[0] + cof11*v[1] + cof12*v[2])
                      + u[2]*(cof02*v[0] + cof12*v[1] + cof22*v[2]);
        }
        if constexpr (d==5) {
            Matrix<4> sum{};
            for (int i=0; i<4; ++i)
                for (int j=0; j<=i; ++j)
                    sum[i][j] = a.width[i][j]+b.width[i][j];
            determinant = positive_determinant<4>(sum);
        }
    }
    const double overlap = weight * a.prefactor*b.prefactor /
                           (determinant*std::sqrt(determinant));
    scalar += overlap;
    if constexpr (d==4) linear += overlap*numerator/determinant;
}

template<int d>
static void compute(int count, int nperm, const double* shapes, const double* global,
                    const double* weights, const double* pair_frames, double range,
                    bool separable, double* out) {
    constexpr int npair = d*(d+1)/2;
    const double form_width = 4 / (range*range);
    const auto* widths = reinterpret_cast<const Matrix<d>*>(shapes);
    const auto* vectors = reinterpret_cast<const Vector<d>*>(global);
    const auto* frames = reinterpret_cast<const Matrix<d>*>(pair_frames);
    std::vector<std::array<SpectatorGaussian<d>,npair>> projected;
    if (separable) {
        // Precompute a projected primitive for each width, permutation and pair.
        // The triangular bra-ket loop reuses these single-primitive results.
        projected.resize(count*nperm);
        #pragma omp parallel for
        for (int j=0; j<count*nperm; ++j)
            for (int k=0; k<npair; ++k)
                projected[j][k] = project_pair<d>(widths[j],vectors[j],frames[k],form_width);
    }

    // Each worker owns a triangular row and mirrors its matrix elements.
    #pragma omp parallel for schedule(dynamic, 1)
    for (int i=0; i<count; ++i) {
        const auto& a = widths[i*nperm];
        const auto& u = vectors[i*nperm];
        for (int j=0; j<=i; ++j) {
            // Each L block stores (overlap, T/K, V/g, rho^2). The interaction
            // slot sums all pairs, with g denoting the scalar strength.
            std::array<double,8> sums{};
            for (int p=0; p<nperm; ++p) {
                if (weights[p] == 0.0) continue;
                const int ket_index = j*nperm+p;
                const auto& b = widths[ket_index];
                const auto& v = vectors[ket_index];
                Matrix<d> sum, cov;
                for (int k=0; k<d; ++k)
                    for (int l=0; l<d; ++l) sum[k][l] = a[k][l]+b[k][l];
                const double det = invert<d>(sum, cov);
                const double overlap = weights[p] / (det * std::sqrt(det));
                double trace = 0, kinetic = 0;
                for (int k=0; k<d; ++k) {
                    trace += cov[k][k];
                    kinetic += dot<d>(a[k], multiply<d>(cov,b[k]));
                }
                trace *= 3;
                kinetic *= 1.5;
                sums[0] += overlap;
                sums[1] += overlap*kinetic;
                sums[3] += overlap*trace;
                Vector<d> cu{}, cv{};
                double inner = 0.;
                if constexpr(d==4) {
                    // Wick contractions of the L=1 factors u.T X_z and v.T X_z.
                    cu = multiply<d>(cov,u);
                    cv = multiply<d>(cov,v);
                    inner = dot<d>(u,cv);
                    sums[4] += overlap*inner;
                    sums[5] += overlap*(kinetic*inner +
                        dot<d>(multiply<d>(b,cu),multiply<d>(a,cv)));
                    sums[7] += overlap*(trace*inner + 2*dot<d>(cu,cv));
                }
                for (int k=0; k<npair; ++k) {
                    if (separable) {
                        add_pair<d>(projected[i*nperm][k], projected[ket_index][k],
                                    weights[p], sums[2], sums[6]);
                    } else {
                        // Local multiplication adds form_width*n*n.T to the sum
                        // width. The determinant lemma gives the overlap ratio.
                        // A rank-one inverse update gives the new P contraction.
                        const auto& n = frames[k][d-1];
                        const double update = form_width/(1. + form_width*dot<d>(n,multiply<d>(cov,n)));
                        const double ratio = update/form_width;
                        const double norm = overlap*ratio*std::sqrt(ratio);
                        sums[2] += norm;
                        if constexpr(d==4)
                            sums[6] += norm*(inner-update*dot<d>(cu,n)*dot<d>(cv,n));
                    }
                }
            }
            for (int k=0; k<8; ++k) {
                out[(i*count+j)*8+k] = sums[k];
                out[(j*count+i)*8+k] = sums[k];
            }
        }
    }
}

// ctypes interface using row-major float64 buffers. d=A-1 (A=2..6) and count
// is n. Widths and vectors have shape [n,nperm,d,d] and [n,nperm,d], with the
// identity permutation first. pair_frames has shape [A*(A-1)/2,d,d], with
// the pair direction in the last row of each frame. out is [n,n,8].
extern "C" void make_matrices(int d, int count, int nperm, const double* widths,
                              const double* vectors, const double* weights,
                              const double* pair_frames, double range, int separable, double* out) {
    if (d == 1) compute<1>(count,nperm,widths,vectors,weights,pair_frames,range,separable,out);
    if (d == 2) compute<2>(count,nperm,widths,vectors,weights,pair_frames,range,separable,out);
    if (d == 3) compute<3>(count,nperm,widths,vectors,weights,pair_frames,range,separable,out);
    if (d == 4) compute<4>(count,nperm,widths,vectors,weights,pair_frames,range,separable,out);
    if (d == 5) compute<5>(count,nperm,widths,vectors,weights,pair_frames,range,separable,out);
}
