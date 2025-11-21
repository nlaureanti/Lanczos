#!/home/nicole/miniconda3/bin/python

"""

    Scrip para calcular filtro de lanczos
    Inputs: arquivo netcdf/dat
    Outputs: imprime o dado de entrada em netcdf, figuras para visualização da filtragem, e output: série filtrada com peso passa baixa, passa alta e a diferença
    Desenvolvido por Nicole C. Laureanti
    nlaureanti@gmail.com
    
"""
#=================================================================================================================
#=================================================================================================================
"""
Applying a filter to a time-series
==================================

This example demonstrates low pass filtering a time-series by applying a
weighted running mean over the time dimension.

The time-series used is the Darwin-only Southern Oscillation index (SOI),
which is filtered using two different Lanczos filters, one to filter out
time-scales of less than two years and one to filter out time-scales of
less than 7 years.==

References
----------

    Duchon C. E. (1979) Lanczos Filtering in One and Two Dimensions.
    Journal of Applied Meteorology, Vol 18, pp 1016-1022.

    Trenberth K. E. (1984) Signal Versus Noise in the Southern Oscillation.
    Monthly Weather Review, Vol 112, pp 326-332

"""

def main():

    view_results=True


    if(len(sys.argv)<=1):
	    print(f"[!!!] Abort. uso: {sys.argv[0]} <arquivo> <file_out>*")
	    print(f'fornecido: {sys.argv} \n\n', '------\t'*9)
	    quit()
    else:
	    print(f"Starting {sys.argv}\n",'------\t'*9)
    fname=sys.argv[1]
    
    try:	      
        matrix_iris = iris.load_cube(fname) #for netcdf inputs
        print(matrix_iris)
        matrix=matrix_iris.data
    except:
        #transform .dat to iris:
        NX=145; NY=73; NT=12629
        matrix=np.empty((NT,NY,NX))   
        matrix=open_dat(fname,NT*NX*NY,(NT,NY,NX))
        
        matrix[matrix<=-1e+33]=np.nan
        matrix_iris=xr.DataArray(matrix ,coords=[('time',range(NT)),    
                        ('latitude',range(NY)),('longitude',range(NX))],
                        name ='matrix_input').to_iris()
                             
    try:
        file_out=sys.argv[2]
    except:
        file_out="output.lanczos_filtered.nc"   
    
    # Dataset definitions:
    t = matrix_iris.coord('time').points
    lon = matrix_iris.coord('longitude').points
    lat = matrix_iris.coord('latitude').points
    
    try:
        units_str=str(matrix_iris.coord('time').units).split(' ')
        print('input time units: ',matrix_iris.coord('time').units)
    except:
        units_str='days since 1948-01-01 00:00:00'

    if (len(matrix.shape) > 3) :
        print('Warning! input file is not 3D, using squeeze to exctract the extra coord(s).')
        print('coords before: ',matrix_iris.coords)        
        matrix=np.squeeze(matrix)  
        matrix_iris= matrix_iris.extract(iris.Constraint(air_pressure=800))
        print(matrix.shape)
        try:
               print('coords after: ',matrix_iris.coords)
        except:
               print('[!!!] Abort! input file has other coords than the used in extract function. Change the script.')
               quit()

    print('time :', t)
    print('lon :', lon)
    print('lat :', lat)
    NT=len(t)
    NX=len(lon)
    NY=len(lat)
          
    print('original time :', NT)
    
    t_vetor=[]
    [t_vetor.append(int(i)) for i in t]
    
    try:
        t0=pd.to_datetime(units_str[2:-1][0])+pd.to_timedelta(t[0],unit=units_str[0])
        t_axis=pd.date_range(start=t0,periods=NT).strftime("%d/%m/%Y")
        t_dates=pd.date_range(start=t0,periods=NT)        
    except:
        t_axis=t
        t_dates=t
   
    
    print('time :', t_dates)    
    da=xr.DataArray(matrix,coords=[('time',t_dates),    
                        ('latitude',lat),('longitude',lon)],
                        name ='matrix_input')    
    if view_results:
        try: #
                da=xr.DataArray(matrix,coords=[('time',t_dates),    
                        ('latitude',lat),('longitude',lon)],
                        name ='matrix_input')
        except:
                da=xr.DataArray(matrix,coords=[('time',range(NT)),    
                        ('latitude',range(NY)),('longitude',range(NX))],
                        name ='mean_matrix_input')
        da.to_netcdf('input.lanczos.nc')
        print('> input: input.lanczos.nc')
        da.mean("latitude").mean("longitude").plot(figsize=(10,8))
        plt.title("Mean for the entire domain")
        plt.show()
        
        print('max ',np.max(matrix))    
    
    # Filter definitions:
    # window length for filters
    window = 25
    print('window =                 ',window,'\n\n')
    undef = -9999.9 # np.nan
    print('undef =                 ',undef,'\n\n')    
    
    # 10-days  90-days 
    weight_high = low_pass_weights(window, 1. / 25.)  #
    weight_low = low_pass_weights(window, 1. / 6.)    
    
    
    highpass_matrix = np.full((len(t),len(lat),len(lon)), np.nan, dtype=np.float32)
    lowpass_matrix = np.full((len(t),len(lat),len(lon)), np.nan, dtype=np.float32)
    bandpass = np.full((len(t),len(lat),len(lon)), np.nan, dtype=np.float32)
#            
#   
    #run filter         
    for x in range(len(lon)):
        for y in range(len(lat)):
#    for x in range(50,54):
#        for y in range(50,54):
            matrix = matrix_iris[:,y,x]
            # apply the filters using the rolling_window method with the weights
            highpass = matrix.rolling_window('time',iris.analysis.MEAN,
				                       len(weight_high),
				                       weights=weight_high)
            lowpass =  matrix.rolling_window('time',iris.analysis.MEAN,
				                        len(weight_low),
				                        weights=weight_low)
            cutdt=(window-1)//2
            highpass_matrix[cutdt:-cutdt,y,x] = highpass.data
            lowpass_matrix[cutdt:-cutdt,y,x] = lowpass.data
#    
#  
#

    print('highpass filter time: ',len(highpass.coord('time').points))
    print('lowpass  filter time: ',len(lowpass.coord('time').points))
    print('Dif =                 ',len(t)-len(lowpass.coord('time').points),'\n\n')
    
               
    bandpass = lowpass_matrix - highpass_matrix
    bandpass = np.where(bandpass == 0, undef, bandpass)  
    
    
    print('saving outputs')
    da_high=xr.DataArray(highpass_matrix ,coords=[('time',t_dates),
                        ('lat',lat),('lon',lon)], name='highpass_matrix')
    da_low=xr.DataArray(lowpass_matrix ,coords=[('time',t_dates),
                        ('lat',lat),('lon',lon)], name='lowpass_matrix')
    da_diff=xr.DataArray(bandpass ,coords=[('time',t_dates),
                        ('lat',lat),('lon',lon)], name='bandpass')                        

            
    ds_=xr.Dataset({'time':t_dates,'lon':lon,'lat':lat,
                'highpass_matrix':da_high,'lowpass_matrix':da_low,'ppt':da_diff})
    
    
    write_nc(ds_, file_out, undef)         

    if view_results:
            matrix = matrix_iris[:,NY//2,NX//2]
            # plot the matrix time series and both filtered versions
            
            print('ploting test')   
            fig = plt.figure(figsize=(14, 10))
            ax = fig.add_subplot(111)    
            
            ax.plot(t_axis,matrix.data, color='k', linewidth=2., linestyle='-', alpha=1., label='no filter')   
            ax.plot(t_axis,highpass_matrix[:,y,x], color='r', linewidth=1., linestyle=':', alpha=.7, label='10-days filter')
            ax.plot(t_axis,lowpass_matrix[:,y,x], color='r', linewidth=1., linestyle='--', alpha=.7, label='90-days filter')
            ax.plot(t_axis,bandpass[:,y,x], color='b', linewidth=2., linestyle='-', alpha=.7, label='bandpass')

            plt.title('Laczos Series')
            plt.xlabel('Time')
            plt.ylabel('Daily matrix')
            plt.legend(fontsize=10)

            xticks = t_axis[:]
            xticklabels = t_axis[:]
            ax.set_xticks(xticks[::window])
            ax.set_xticklabels(xticklabels[::window], rotation=90)
            
            plt.grid(True)
            
            plt.savefig('fig_filtering-10-90days.png')
            
            ax.set_xticks(t_axis[0:NT//3:NT//30])
            ax.set_xticklabels(t_axis[0:NT//3:NT//30], rotation=90) 
            plt.xlim([t_axis[0], t_axis[NT//3]])
            plt.savefig('fig_filtering-10-90days_zoom.png')
            
  
            plt.show()
            
    



#=============================================================================
def low_pass_weights(window, cutoff):
    """Calculate weights for a low pass Lanczos filter.

    Args:

    window: int
        The length of the filter window.

    cutoff: float
        The cutoff frequency in inverse time steps.

    """
    order = ((window - 1) // 2 ) + 1
    nwts = 2 * order + 1
    w = np.zeros([nwts])
    n = nwts // 2
    w[n] = 2 * cutoff
    k = np.arange(1., n)
    sigma = np.sin(np.pi * k / n) * n / (np.pi * k)
    firstfactor = np.sin(2. * np.pi * cutoff * k) / (np.pi * k)
    w[n-1:0:-1] = firstfactor * sigma
    w[n+1:-1] = firstfactor * sigma
    return w[1:-1]
    
#=============================================================================
def open_dat(fname,size,dims):
    """
    Opens file.dat
    """
    import array
    data = array.array('f')
    f = open(fname, 'rb')
    data.fromfile(f,size)
    matrix=np.reshape(data,dims)
    print('datain: =                 ',matrix.shape)    
    #print (np.max(matrix))
    return matrix

#=============================================================================
def write_nc(ds_, fname='nc_teste.nc', fill_value=1e20):
    print(f'writing output in {fname}')


    print(ds_)
    for v in ds_:
        ds_[v].encoding['_FillValue']=fill_value
        ds_[v].encoding['missing_value']=fill_value
        ds_[v].encoding['dtype']=np.float32
    for v in ds_.coords:
        ds_[v].encoding['_FillValue']=fill_value
        ds_[v].encoding['missing_value']=fill_value
        ds_[v].encoding['dtype']=np.float32
        
    for coordx,coordy in [("lon","lat"),("x","y"),("longitude","latitude"),
                                  ("xu_ocean","yu_ocean"),("xt_ocean","yt_ocean")]:
                        try:
                                ds_[coordx].attrs={'standard_name':"longitude",
                                        'long_name' : "geographic_longitude",
                                        'axis' : "X",
                                        'cartesian_axis' : "X",
                                        'units' : "degrees_east"}
                                ds_[coordy].attrs={'standard_name' : "latitude",
                                            'long_name' : "geographic_latitude",
                                            'axis' : "Y",
                                            'cartesian_axis' : "Y",
                                            'units' : "degrees_north"}
                        except: 
                                pass    
                               
               
    for coordz in ["lev","lev_2",'z',"z_l","st_ocean"]:
        try:
                ds_[coordz].attrs={'axis' : "Z", 'cartesian_axis' : "Z",
                       'positive' : "down", 'units' : "milibar", 'long_name' : "Level"}
        except: 
                pass
        


    #ds_.time.attrs={"calendar":"365_day"}
    ds_.to_netcdf( fname,unlimited_dims=('time')  )
    print(f'>{fname} saved')    

if __name__ == '__main__':
        import numpy as np
        import matplotlib.pyplot as plt
        import iris
        from cftime import num2date
        import xarray as xr
        import pandas as pd
        import sys
        import iris.plot as iplot
        main()
