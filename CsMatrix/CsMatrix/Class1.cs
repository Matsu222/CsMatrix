using System;
using System.Collections.Generic;
using System.ComponentModel;
using System.Diagnostics;
using System.Linq;
using System.Text;
using System.Threading;
using System.Threading.Tasks;

namespace CsMatrix
{
    /// <summary>
    /// 行列
    /// </summary>
    public class Matrix
    {
        /// <summary>行の大きさ</summary>
        public int Rows => _data.GetLength(0);
        /// <summary>列の大きさ</summary>
        public int Cols => _data.GetLength(1);

        /// <summary>要素データ</summary>
        private double[,] _data;

        /// <summary>
        /// コンストラクタ
        /// </summary>
        public Matrix()
        {
            _data = new double[1, 1];
        }

        /// <summary>
        /// サイズ指定付きコンストラクタ
        /// </summary>
        /// <param name="rows">行の大きさ</param>
        /// <param name="cols">列の大きさ</param>
        public Matrix(int rows, int cols)
        {
            _data = new double[Math.Min(rows, 1), Math.Min(cols, 1)];
        }

        /// <summary>
        /// 初期化つきコンストラクタ
        /// </summary>
        /// <param name="a">初期化行列</param>
        public Matrix(Matrix a)
        {
            _data = new double[a.Rows, a.Cols];
            for (int i = 0; i < a.Rows; i++)
            {
                for (int j = 0; j < a.Cols; j++)
                {
                    _data[i, j] = a[i, j];
                }
            }
        }

        /// <summary>
        /// インデクサ
        /// </summary>
        /// <param name="row">行</param>
        /// <param name="col">列</param>
        /// <returns>要素</returns>
        public double this[int row, int col]
        {
            get => _data[row, col];
            set => _data[row, col] = value;
        }

        /// <summary>
        /// 行列の加算
        /// </summary>
        /// <param name="a">行列a</param>
        /// <param name="b">行列b</param>
        /// <returns>2つの行列の和</returns>
        public static Matrix operator +(Matrix a, Matrix b)
        {
            if (a.Rows != b.Rows | a.Cols != b.Cols) throw new ArgumentException("Matrix sizes unmatch");
            var Ret = new Matrix(a.Rows, a.Cols);
            for (int i = 0; i < a.Rows; i++)
            {
                for (int j = 0; j < a.Cols; j++)
                {
                    Ret[i, j] = a[i, j] + b[i, j];
                }
            }
            return Ret;
        }

        /// <summary>
        /// 行列の減算
        /// </summary>
        /// <param name="a">行列a</param>
        /// <param name="b">行列b</param>
        /// <returns>2つの行列の差</returns>
        public static Matrix operator -(Matrix a, Matrix b)
        {
            return a + (-1 * b);
        }

        /// <summary>
        /// 行列の定数倍
        /// </summary>
        /// <param name="a">行列a</param>
        /// <param name="b">スカラ値</param>
        /// <returns>行列aの全要素をb倍した行列</returns>
        public static Matrix operator *(Matrix a, double b)
        {
            var Ret = new Matrix(a.Rows, a.Cols);
            for (int i = 0; i < a.Rows; i++)
            {
                for (int j = 0; j < a.Cols; j++)
                {
                    Ret[i, j] = a[i, j] * b;
                }
            }
            return Ret;
        }

        /// <summary>
        /// 行列の定数倍
        /// </summary>
        /// <param name="a">スカラ値</param>
        /// <param name="b">行列b</param>
        /// <returns>行列bの全要素a倍した行列</returns>
        public static Matrix operator *(double a, Matrix b)
        {
            return b * a;
        }

        /// <summary>
        /// 行列同士の乗算
        /// </summary>
        /// <param name="a">行列a</param>
        /// <param name="b">行列b</param>
        /// <returns>行列aと行列bの乗算</returns>
        public static Matrix operator *(Matrix a, Matrix b)
        {
            if (a.Cols != b.Rows) throw new ArgumentException("Matrix sizes cannot be multiplied.");

            var Ret = new Matrix(a.Rows, b.Cols);
            for (int i = 0; i < a.Rows; i++)
            {
                for (int j = 0; j < b.Cols; j++)
                {
                    for (int k = 0; k < a.Cols; k++)
                    {
                        Ret[i, j] += a[i, k] * b[k, j];
                    }

                }
            }
            return Ret;
        }

        /// <summary>
        /// 行列の転置を取得
        /// </summary>
        /// <returns>転置行列</returns>
        public Matrix Transpose()
        {
            var Ret = new Matrix(Cols, Rows);
            for (int i = 0; i < Rows; i++)
            {
                for (int j = 0; j < Cols; j++)
                {
                    Ret[j, i] = this[i, j];
                }
            }
            return Ret;
        }

        /// <summary>
        /// 行列式の取得
        /// </summary>
        /// <returns>行列式</returns>
        public double Determinant()
        {
            if (!LUDecomposition(out _, out Matrix U, out _, out int sign)) return 0;

            var Det = (double)sign;
            for (int i = 0; i < Rows; i++) Det *= U[i, i];

            return Det;
        }

        /// <summary>
        /// 逆行列の取得
        /// </summary>
        /// <returns>逆行列</returns>
        public Matrix Inverse()
        {
            int n = Rows;
            if (!LUDecomposition(out Matrix L, out Matrix U, out int[] pivot, out _)) throw new InvalidOperationException("\r\nThis matrix is ​​singular and has no inverse.");

            var Inv = new Matrix(n, n);

            for (int col = 0; col < n; col++)
            {
                // 単位行列の col 列
                double[] e = new double[n];
                e[pivot[col]] = 1;

                // Ly = e（前進代入）
                double[] y = new double[n];
                for (int i = 0; i < n; i++)
                {
                    y[i] = e[i];
                    for (int j = 0; j < i; j++) y[i] -= L[i, j] * y[j];
                }

                // Ux = y（後退代入）
                double[] x = new double[n];
                for (int i = n - 1; i >= 0; i--)
                {
                    x[i] = y[i];
                    for (int j = i + 1; j < n; j++) x[i] -= U[i, j] * x[j];
                    x[i] /= U[i, i];
                }

                // 列に代入
                for (int row = 0; row < n; row++)
                {
                    Inv[row, col] = x[row];
                }
            }

            return Inv;
        }

        /// <summary>
        /// 連立方程式を解く
        /// </summary>
        /// <param name="b"></param>
        /// <returns></returns>
        public double[] SolveLinearSystemLU(double[] b)
        {
            int n = Rows;

            if (Rows != Cols) throw new InvalidOperationException("The coefficient matrix must be square.。");

            if (b.Length != n) throw new ArgumentException("The size of b does not match the number of rows in the matrix");

            // LU分解（ピボット付き）
            if (!LUDecomposition(out Matrix L, out Matrix U, out int[] pivot, out _)) throw new InvalidOperationException("Unable to find a solution due to singular matrix.。");

            // b の順序を pivot に従って並べ替えたものを作る
            double[] bPermuted = new double[n];
            for (int i = 0; i < n; i++) bPermuted[i] = b[pivot[i]];

            // Ly = Pb の前進代入
            double[] y = new double[n];
            for (int i = 0; i < n; i++)
            {
                y[i] = bPermuted[i];
                for (int j = 0; j < i; j++) y[i] -= L[i, j] * y[j];
            }

            // Ux = y の後退代入
            double[] x = new double[n];
            for (int i = n - 1; i >= 0; i--)
            {
                x[i] = y[i];
                for (int j = i + 1; j < n; j++) x[i] -= U[i, j] * x[j];
                x[i] /= U[i, i];
            }

            return x;
        }

        /// <summary>
        /// Ax=bとなるような多項式近似の係数を最小二乗法にて計算
        /// </summary>
        /// <param name="A">mxnの係数配列</param>
        /// <param name="b">長さnの配列</param>
        /// <returns>係数配列(次数が低い順に格納されます)</returns>
        public static double[] LeastSquares(double[,] A, double[] b)
        {
            int m = A.GetLength(0); // 行数
            int n = A.GetLength(1); // 列数

            if (b.Length != m) throw new ArgumentException("The size of b does not match the number of rows in A.");

            // A^T A の計算（n×n）
            Matrix AtA = new Matrix(n, n);
            for (int i = 0; i < n; i++)
            {
                for (int j = 0; j < n; j++)
                {
                    double sum = 0;
                    for (int k = 0; k < m; k++) sum += A[k, i] * A[k, j];
                    AtA[i, j] = sum;
                }
            }

            // A^T b の計算（n次元）
            double[] Atb = new double[n];
            for (int i = 0; i < n; i++)
            {
                double sum = 0;
                for (int k = 0; k < m; k++) sum += A[k, i] * b[k];
                Atb[i] = sum;
            }

            // (A^T A) x = A^T b を解く
            return AtA.SolveLinearSystemLU(Atb).Reverse().ToArray();
        }


        /// <summary>
        /// LU分解を実施
        /// </summary>
        /// <param name="L">L行列</param>
        /// <param name="U">U行列</param>
        /// <param name="pivot"></param>
        /// <param name="sign"></param>
        /// <returns>エラー発生でtrue</returns>
        private bool LUDecomposition(out Matrix L, out Matrix U, out int[] pivot, out int sign)
        {
            int n = Rows;
            if (Rows != Cols) throw new InvalidOperationException("LU decomposition is only applicable to square matrices");

            L = new Matrix(n, n);
            U = new Matrix(n, n);
            pivot = new int[n];
            sign = 1;

            var A = new Matrix(this);

            for (int i = 0; i < n; i++) pivot[i] = i;

            for (int k = 0; k < n; k++)
            {
                // ピボット選択（部分ピボット）
                double max = Math.Abs(A[k, k]);
                int maxRow = k;

                for (int i = k + 1; i < n; i++)
                {
                    max = Math.Max(A[i, k], max);
                    if (Math.Abs(A[i, k]) > max) maxRow = i;
                }
                // 特異行列（逆行列なし）
                if (max == 0) return true;

                if (k != maxRow)
                {
                    // 行の交換
                    for (int j = 0; j < n; j++)
                    {
                        double tmp = A[k, j];
                        A[k, j] = A[maxRow, j];
                        A[maxRow, j] = tmp;
                    }

                    int temp = pivot[k];
                    pivot[k] = pivot[maxRow];
                    pivot[maxRow] = temp;

                    sign *= -1;
                }

                for (int i = k + 1; i < n; i++)
                {
                    A[i, k] /= A[k, k];
                    for (int j = k + 1; j < n; j++) A[i, j] -= A[i, k] * A[k, j];
                }
            }

            // LとUの構築
            for (int i = 0; i < n; i++)
            {
                for (int j = 0; j < n; j++)
                {
                    if (i > j) L[i, j] = A[i, j];
                    else if (i == j) L[i, j] = 1;

                    if (i == j) U[i, j] = A[i, j];
                    else if (i < j) U[i, j] = A[i, j];
                }
            }

            return false;
        }
    }
}
