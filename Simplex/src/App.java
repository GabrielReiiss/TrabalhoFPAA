public class App {

    static final double EPS = 1e-9;

    static int    n, m;   // tamanhos de N e B
    static int[]  N, B;   // indices das variaveis nao-basicas / basicas (indexados em 1, conforme CLRS)
    static double[][] A;  // A[i][j]: coef. de x_{N[j]} na equacao de x_{B[i]}
    static double[] b;    // b[i]:    lado direito da equacao de x_{B[i]}
    static double[] c;    // c[j]:    coef. de x_{N[j]} na funcao objetivo
    static double  v;     // constante da funcao objetivo

    // PIVOT(N, B, A, b, c, v, l, e)  -  CLRS p.871
    // l: linha em B[] (variavel sainte) | e: coluna em N[] (variavel entrante)
    static void pivot(int l, int e) {
        double ale = A[l][e];

        b[l] /= ale;
        for (int j = 0; j < n; j++)
            if (j != e) A[l][j] /= ale;
        A[l][e] = 1.0 / ale;          // A[l][e] agora vale 1/ale

        for (int i = 0; i < m; i++) {
            if (i == l) continue;
            double aie = A[i][e];
            b[i]   -= aie * b[l];
            for (int j = 0; j < n; j++)
                if (j != e) A[i][j] -= aie * A[l][j];
            A[i][e] = -aie * A[l][e]; // = -aie / ale
        }

        double ce = c[e];
        v += ce * b[l];
        for (int j = 0; j < n; j++)
            if (j != e) c[j] -= ce * A[l][j];
        c[e] = -ce * A[l][e];         // = -ce / ale

        int aux = B[l]; B[l] = N[e]; N[e] = aux;
    }

    // INITIALIZE-SIMPLEX  -  CLRS p.887
    // Retorna false quando o PL e inviavel.
    static boolean inicializarSimplex(double[][] Aorig, double[] bOrig, double[] cOrig) {
        int nOrig = cOrig.length;
        int mOrig = bOrig.length;

        int k = 0;
        for (int i = 1; i < mOrig; i++)
            if (bOrig[i] < bOrig[k]) k = i;

        if (bOrig[k] >= -EPS) {
            n = nOrig; m = mOrig;
            N = new int[n]; B = new int[m];
            A = new double[m][n]; b = new double[m]; c = new double[n]; v = 0;
            for (int j = 0; j < n; j++) N[j] = j + 1;
            for (int i = 0; i < m; i++) B[i] = n + i + 1;
            for (int i = 0; i < m; i++) {
                b[i] = bOrig[i];
                for (int j = 0; j < n; j++) A[i][j] = Aorig[i][j];
            }
            for (int j = 0; j < n; j++) c[j] = cOrig[j];
            return true;
        }

        // PL auxiliar L_aux: variavel extra x_0 (indice 0), objetivo maximizar -x_0.
        // Restricao i: x_{nOrig+i+1} = bOrig[i] + x_0 - soma(Aorig[i][j]*x_{j+1})
        //   => A[i][0] = -1 (coef. de x_0 na soma das nao-basicas)
        n = nOrig + 1; m = mOrig;
        N = new int[n]; B = new int[m];
        A = new double[m][n]; b = new double[m]; c = new double[n]; v = 0;

        N[0] = 0; // x_0 auxiliar
        for (int j = 1; j <= nOrig; j++) N[j] = j;
        for (int i = 0; i < m; i++) B[i] = nOrig + i + 1;

        for (int i = 0; i < m; i++) {
            b[i] = bOrig[i];
            A[i][0] = -1.0;
            for (int j = 0; j < nOrig; j++) A[i][j + 1] = Aorig[i][j];
        }
        c[0] = -1.0; // maximizar -x_0

        // Pivot inicial: x_0 entra (col 0), x_{nOrig+k+1} sai (linha k)
        pivot(k, 0);

        // Regra de Bland para evitar ciclagem
        while (true) {
            int idxEntr = -1;
            for (int j = 0; j < n; j++)
                if (c[j] > EPS && (idxEntr == -1 || N[j] < N[idxEntr])) idxEntr = j;
            if (idxEntr == -1) break;

            int idxSai = -1; double razaoMin = Double.MAX_VALUE;
            for (int i = 0; i < m; i++) {
                if (A[i][idxEntr] > EPS) {
                    double razao = b[i] / A[i][idxEntr];
                    if (razao < razaoMin - EPS || (Math.abs(razao - razaoMin) < EPS && (idxSai == -1 || B[i] < B[idxSai]))) {
                        razaoMin = razao; idxSai = i;
                    }
                }
            }
            if (idxSai == -1) break;
            pivot(idxSai, idxEntr);
        }

        if (v < -EPS) return false;

        // Se x_0 ainda e basica, realiza pivot degenerado para retira-la
        for (int i = 0; i < m; i++) {
            if (B[i] == 0) {
                int idxEntr = -1;
                for (int j = 0; j < n; j++)
                    if (N[j] != 0 && Math.abs(A[i][j]) > EPS) { idxEntr = j; break; }
                if (idxEntr >= 0) pivot(i, idxEntr);
                break;
            }
        }

        int colunaX0 = -1;
        for (int j = 0; j < n; j++) if (N[j] == 0) { colunaX0 = j; break; }

        int novoTamN = n - 1;
        int[]      novoN = new int[novoTamN];
        double[][] novaA = new double[m][novoTamN];
        double[]   novoC = new double[novoTamN];
        for (int j = 0, coluna = 0; j < n; j++) {
            if (j == colunaX0) continue;
            novoN[coluna] = N[j];
            for (int i = 0; i < m; i++) novaA[i][coluna] = A[i][j];
            coluna++;
        }
        n = novoTamN; N = novoN; A = novaA; c = novoC; v = 0;

        // Restaura funcao objetivo original, substituindo variaveis ja basicas
        for (int jOrig = 0; jOrig < nOrig; jOrig++) {
            double coef = cOrig[jOrig];
            if (Math.abs(coef) < EPS) continue;
            int idxVar = jOrig + 1;

            int linhaBasica = -1;
            for (int i = 0; i < m; i++) if (B[i] == idxVar) { linhaBasica = i; break; }

            if (linhaBasica >= 0) {
                v += coef * b[linhaBasica];
                for (int j = 0; j < n; j++) c[j] -= coef * A[linhaBasica][j];
            } else {
                for (int j = 0; j < n; j++) if (N[j] == idxVar) { c[j] += coef; break; }
            }
        }
        return true;
    }

    // SIMPLEX(A, b, c)  -  CLRS p.872
    // Retorna x[1..nOrig] (indexado em 1) ou null se inviavel/ilimitado.
    static double[] simplex(double[][] Aentrada, double[] bEntrada, double[] cEntrada) {
        int nOrig = cEntrada.length;

        System.out.println("=== INITIALIZE-SIMPLEX ===");
        if (!inicializarSimplex(Aentrada, bEntrada, cEntrada)) {
            System.out.println("Resultado: INVIAVEL");
            return null;
        }
        imprimirFormaSlack("Forma slack inicial");

        int iteracao = 0;
        while (true) {
            // Regra de Bland: menor indice com c[j] > 0
            int idxEntr = -1;
            for (int j = 0; j < n; j++)
                if (c[j] > EPS && (idxEntr == -1 || N[j] < N[idxEntr])) idxEntr = j;
            if (idxEntr == -1) break; // todos c[j] <= 0: solucao otima

            // Teste da razao minima; regra de Bland para empates
            int idxSai = -1; double razaoMin = Double.MAX_VALUE;
            for (int i = 0; i < m; i++) {
                if (A[i][idxEntr] > EPS) {
                    double razao = b[i] / A[i][idxEntr];
                    if (razao < razaoMin - EPS || (Math.abs(razao - razaoMin) < EPS && (idxSai == -1 || B[i] < B[idxSai]))) {
                        razaoMin = razao; idxSai = i;
                    }
                }
            }
            if (idxSai == -1) {
                System.out.println("Resultado: ILIMITADO");
                return null;
            }

            System.out.printf("%n=== ITERACAO %d ===%n", ++iteracao);
            System.out.printf("  Variavel entrante : x%d%n", N[idxEntr]);
            System.out.printf("  Variavel sainte   : x%d%n", B[idxSai]);
            pivot(idxSai, idxEntr);
            imprimirFormaSlack("Apos pivot");
        }

        double[] x = new double[nOrig + 1]; // indexado em 1
        for (int i = 0; i < m; i++)
            if (B[i] >= 1 && B[i] <= nOrig) x[B[i]] = b[i];
        return x;
    }

    static void imprimirFormaSlack(String rotulo) {
        System.out.println("\n  [" + rotulo + "]");
        System.out.printf("  z = %.4f", v);
        for (int j = 0; j < n; j++)
            if (Math.abs(c[j]) > EPS)
                System.out.printf(" %+.4f·x%d", c[j], N[j]);
        System.out.println();
        for (int i = 0; i < m; i++) {
            System.out.printf("  x%d = %.4f", B[i], b[i]);
            for (int j = 0; j < n; j++)
                if (Math.abs(A[i][j]) > EPS)
                    System.out.printf(" %+.4f·x%d", -A[i][j], N[j]);
            System.out.println();
        }
    }

    public static void main(String[] args) {
        System.out.println("========================================");
        System.out.println("            Metodo Simplex ");
        System.out.println("========================================");
        System.out.println();
        System.out.println("Maximizar  : 3x1 + x2 + 2x3");
        System.out.println("Sujeito a  :  x1 +  x2 + 3x3 <= 30");
        System.out.println("             2x1 + 2x2 + 5x3 <= 24");
        System.out.println("             4x1 +  x2 + 2x3 <= 36");
        System.out.println("             x1, x2, x3 >= 0");
        System.out.println();

        double[][] A = {{ 1, 1, 3 },
                        { 2, 2, 5 },
                        { 4, 1, 2 }};
        double[]   b = { 30, 24, 36 };
        double[]   c = {  3,  1,  2 };

        double[] x = simplex(A, b, c);

        System.out.println("\n========================================");
        System.out.println("            SOLUCAO OTIMA");
        System.out.println("========================================");
        if (x == null) {
            System.out.println("Sem solucao (inviavel ou ilimitado).");
        } else {
            for (int i = 1; i < x.length; i++)
                System.out.printf("  x%d = %.4f%n", i, x[i]);
            System.out.printf("  Valor objetivo z = %.4f%n", v);
            System.out.println("\n  (Esperado: x1=8, x2=4, x3=0, z=28)");
        }
    }
}