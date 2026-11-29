#ifndef GUARD_CollisionOperator_h
#define GUARD_CollisionOperator_h

//-------------------------------------------------------------------------------------------
//
// CollisionOperator.h
//
// Author: Struan Robertson
// Date:   26/Feb/2011
//
// This header file contains the declaration of the CollisionOperator class.
// This class will implement the master equation collision operator.
//
//-------------------------------------------------------------------------------------------

#include "dMatrix.h"
#include "ReactionManager.h"

namespace mesmer
{

  typedef std::map<Reaction*, double, Reaction::ReactionPtrLess> YieldMap;
  typedef std::map<std::string, double> MolFracMap;

  // Forward declarations.
  struct AnalysisData;
  class ConditionsManager;

  class CollisionOperator
  {
  public:

    // Constructor
    CollisionOperator();

    // Destructor.
    virtual ~CollisionOperator();

    // Initialize the collision operator object.
    bool initialize(MoleculeManager *pMoleculeManager, ReactionManager *pReactionManager, ConditionsManager *pConditionManager);

    void setPrecision(Precision precision) { m_precision = precision; }

    // Calculate the equilibrium fraction of each species in the system.
    bool calculateEquilibriumFractions(MesmerEnv &mEnv);

    // Build reaction operator for system.
    bool BuildReactionOperator(MesmerEnv &mEnv, MesmerFlags& mFlags, bool writeReport = false);

    // Diagonalize the reaction operator.
    void diagReactionOperator(const MesmerFlags &mFlags, const MesmerEnv &mEnv, AnalysisData* analysisData = NULL);

    // Calculate the time evolution of the system
    bool timeEvolution(MesmerFlags& mFlags, AnalysisData* analysisData);

    // Calculates the Bartis-Widom macroscopic rate coefficients.
    bool BartisWidomPhenomenologicalRates(qdMatrix& rates, qdMatrix& lossRates, MesmerFlags& mFlags, AnalysisData* genAnlData = NULL);

    // Calculates the Bartis-Widom macroscopic rate coefficients, using the contracted basis set eigenvectors.
    bool BartisWidomBasisSetRates(qdMatrix& rates, MesmerFlags& mFlags);

    // Write out phenomenological rate coefficients.
    bool PrintPhenomenologicalRates(qdMatrix& Kr, qdMatrix& Kp, MesmerFlags& mFlags, AnalysisData* analysisData);

    // Locate species in macroscopic index.
    int getSpeciesSequenceIndex(const std::string ref) const;

    // Locate sink in product rate matrix.
    int getSinkSequenceIndex(const std::string ref) const;

    // Accessor to get specified eigenvalue.
    double getEigenvalue(size_t idEigenvalue) const;

    // Calculate Yields
    void calculateYields(YieldMap &yieldMap, double &time) const;

    // Calculate Mole Fraction
    void calculateMoleFraction(MolFracMap &molMap, double& time) const;

    // Calculate Trace
    void calculateTrace(const std::string &ref, std::vector<double> &times, std::vector<double> &signal) const;

    bool parseDataForGrainProfileAtTime(PersistPtr pp);

    bool printGrainProfileAtTime(AnalysisData* genAnlData = NULL);

    bool hasGrainProfileData() { return !m_GrainProfileAtTimeData.empty(); }

    // Accessor for phenomenological rates.
    void get_phenRates(std::map<std::string, double> &phenRates) const { phenRates = m_phenomenlogicalRates; };

  private:

    // Sets grain parameters and determines system environment.
    bool SetGrainParams(MesmerEnv &mEnv, const MesmerFlags& mFlags, const double minEne, const double maxEne, bool writeReport);

    // Set up max energy above the top hill automatically
    void SetMaximumCellEnergy(MesmerEnv &mEnv, const MesmerFlags& mFlags);

    // Construct a transition matrix based on grains.
    template<class T>
    void constructGrainMatrix(MesmerEnv &mEnv, MesmerFlags& mFlags);

    // Calculate effective temperature, were necessary accounting for a radiation field.
    template<class T>
    void effectiveBeta(MesmerEnv& mEnv);

    // Calculate the square length of the projection of a Boltzmann distribution by an arbitarty matrix. 
    template<class T>
    double lenBoltzProjection(Molecule* isomer, TMatrix<T>* egme);


    // Construct a transition matrix based on collision operator eigenfunctions.
    void constructBasisMatrix(MesmerEnv &mEnv);

    // Locate all sinks in the relevant isomer or source map. 
    void locateSinks();

    // Add diffusive loss terms to collision matrix.
    void AddDiffusiveLossTerms(const double rMeanOmega);

    void printReactionOperator(const MesmerFlags &mFlags);

    bool produceEquilibriumVector();

    bool produceInitialPopulationVector(vector<qd_real>& initDist) const;

    bool projectedInitialDistrbtn(vector<qd_real>& initDist) const;

    // Calculate the equilibrium fraction for systems with second order terms
    // using an iterative approach.
    bool iterativeEquiSln(qdMatrix &eqMatrix, vector<qd_real> &eqFraction, size_t idxr, size_t idxs);

    // Calculate the equilibrium fraction for system based on statistical mechanics.
    bool thermodynamicFractions(MesmerEnv &mEnv, vector<qd_real> &eqFraction);

    // Method to calculate points of interest on the time axis.
    bool timeAxisPoints(MesmerFlags& mFlags, vector<double>& timePoints);

    // Method to integrate the phenomenological rate equations using BW coefficients.
    bool PhenomenologicalIntegration(qdMatrix& Z_matrix, qdMatrix& Zinv, qdMatrix& Egv, MesmerFlags& mFlags);

    // Method for printing the ratio matrix, used to determine if species are in equilibrium.
    bool printRatioMatrix(qdMatrix& Z_matrix, vector<qd_real>& speciesPopn) const;

    // Location of the molecule manager.
    MoleculeManager *m_pMoleculeManager;

    // Location of the reaction mananger.
    ReactionManager *m_pReactionManager;

    // Location of the reaction mananger.
    ConditionsManager *m_pConditionManager;

    // Maps the location of individual reactant collision operator and source terms in the reaction operator.
    Reaction::molMapType    m_isomers;
    Reaction::molMapType    m_sources;

    typedef std::map<Reaction*, int, Reaction::ReactionPtrLess> sinkMap;

    sinkMap                 m_sinkRxns;

    // Mean collision frequency.
    double                  m_meanOmega;

    // The system transition matrix and associated eigenvalues and eigenvectors.
    Precision               m_precision;
    qdMatrix               *m_reactionOperator;
    qdMatrix               *m_eigenvectors;
    std::vector<qd_real>    m_eigenvalues;

    // Map modelled molecules (isomers + sources) with their sequence in the transition matrix.
    Reaction::molMapType    m_SpeciesSequence;

    // Equilibrium distribution.
    std::vector<qd_real>    m_eqVector;
    size_t                  m_eqVecSize;

    bool                    m_punchSymbolGathered;

    // Species, times for printDataForGrainProfileAtTime
    std::vector<std::pair<Molecule*, std::vector<double> > > m_GrainProfileAtTimeData;

    // Map relating reactions with phenomenological rate coefficients.
    std::map<std::string, double> m_phenomenlogicalRates;
  };

}
#endif // GUARD_CollisionOperator_h
